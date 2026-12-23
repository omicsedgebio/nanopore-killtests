"""Step 3: sample per-read features from one unit (PROTOCOL_A.md, Read sampling 2-5).

Usage:
  python -m killtest_a.sample UNIT genes.bed candidates.tsv sirv.fa OUTDIR [--max-genes N] [--max-sirv N]

Writes OUTDIR/UNIT.reads.tsv (gene and SIRV reads) and OUTDIR/UNIT.m6a.tsv (per-read calls at
candidate m6A sites). Streams the public BAM by HTTPS range requests; nothing else is kept.
"""

from __future__ import annotations

import argparse
import contextlib
import json
import os
import subprocess
import sys
import tempfile
import time
from collections import defaultdict

import pysam

from .common import UNITS, body_speed, hash_unit, parse_time, unit_urls
from .genes import read_counts

TARGET = {"DRB": 300, "RNA": 1200}
MIN_MAPQ = 10
M6A_PROB = 0.5
RETRIES = 5


def retry(fn, *args, what="step"):
    """Run fn with retries: public S3 reads occasionally fail transiently."""
    for attempt in range(1, RETRIES + 1):
        try:
            return fn(*args)
        except (OSError, RuntimeError, subprocess.CalledProcessError) as e:
            if attempt == RETRIES:
                raise
            print(f"{what}: attempt {attempt} failed ({e}); retrying", file=sys.stderr)
            time.sleep(10 * attempt)
    return None


FIELDS = ["unit", "read_id", "set", "feature", "pt", "pa_end", "ns", "du", "t_hours", "ch", "mx", "er", "qs",
          "qlen", "speed", "barcode", "flowcell"]


def rg_info(header: dict) -> dict[str, dict]:
    out = {}
    for rg in header.get("RG", []):
        ds = dict(kv.split("=", 1) for kv in rg.get("DS", "").split() if "=" in kv)
        out[rg["ID"]] = {"barcode": rg.get("SM", "NA"), "flowcell": rg.get("PU", "NA"),
                         "t0": parse_time(ds["acquisition_start_time"]) if "acquisition_start_time" in ds else None}
    return out


def tag(read, name, default=None):
    return read.get_tag(name) if read.has_tag(name) else default


def features(read, rgs, unit, kind, feature) -> dict:
    rg = rgs.get(tag(read, "RG", ""), {"barcode": "NA", "flowcell": "NA", "t0": None})
    pa = list(tag(read, "pa", []) or [])
    ns = int(tag(read, "ns", 0))
    st = tag(read, "st")
    t = (parse_time(st) - rg["t0"]) / 3600 if st and rg["t0"] is not None else None
    qlen = read.query_length or len(read.query_sequence or "")
    sp = body_speed(qlen, ns, pa)
    return {"unit": unit, "read_id": read.query_name, "set": kind, "feature": feature,
            "pt": int(tag(read, "pt", -1)), "pa_end": pa[2] if len(pa) > 2 else -1, "ns": ns,
            "du": round(float(tag(read, "du", 0.0)), 4), "t_hours": None if t is None else round(t, 4),
            "ch": int(tag(read, "ch", -1)), "mx": int(tag(read, "mx", -1)), "er": tag(read, "er", "NA"),
            "qs": round(float(tag(read, "qs", 0.0)), 3), "qlen": qlen,
            "speed": None if sp is None else round(sp, 2), "barcode": rg["barcode"], "flowcell": rg["flowcell"]}


def load_candidates(path: str) -> dict[tuple[str, str], set[int]]:
    c: dict[tuple[str, str], set[int]] = defaultdict(set)
    with open(path) as fh:
        next(fh)
        for line in fh:
            chrom, pos, strand, *_ = line.rstrip("\n").split("\t")
            c[(chrom, strand)].add(int(pos))
    return c


def m6a_calls(read, sites: set[int]) -> list[tuple[int, int]]:
    """(ref_pos, 0/1) for candidate sites covered by an aligned base of this read."""
    if not sites:
        return []
    ref_of = {q: r for q, r in read.get_aligned_pairs(matches_only=True) if r in sites}
    if not ref_of:
        return []
    prob = {}
    for (_base, _strand, code), calls in (read.modified_bases or {}).items():
        if code == "a":
            for qpos, q in calls:
                prob[qpos] = (q + 0.5) / 256
    return [(r, int(prob.get(q, 0.0) >= M6A_PROB)) for q, r in ref_of.items()]


def sample_genes(unit, bam_url, genes_bed, cand, frac, max_genes):
    kept: dict[str, dict] = {}
    seen: dict[str, int] = defaultdict(int)
    calls: dict[str, list] = {}
    with open(genes_bed) as fh:
        genes = [ln.rstrip("\n").split("\t") for ln in fh]
    with pysam.AlignmentFile(bam_url, "rb") as bam:
        rgs = rg_info(bam.header.to_dict())

    handle: dict[str, pysam.AlignmentFile | None] = {"bam": None}

    def one_gene(chrom, s, e, gid, strand):
        # a gene is read completely or not at all, so a retry never double-counts;
        # the connection is reopened only after a failure
        rev = strand == "-"
        got = []
        try:
            if handle["bam"] is None:
                handle["bam"] = pysam.AlignmentFile(bam_url, "rb")
            for read in handle["bam"].fetch(chrom, int(s), int(e)):
                if read.is_unmapped or read.is_secondary or read.is_supplementary or read.mapping_quality < MIN_MAPQ:
                    continue
                if read.is_reverse != rev or hash_unit(read.query_name) >= frac:
                    continue
                sites = cand.get((chrom, strand), set())
                got.append((read.query_name, features(read, rgs, unit, "gene", gid),
                            [(f"{chrom}:{r}:{strand}", v) for r, v in m6a_calls(read, sites)]))
        except (OSError, RuntimeError):
            # closing a reset connection can itself raise; drop the handle either way
            bam, handle["bam"] = handle["bam"], None
            if bam is not None:
                with contextlib.suppress(OSError):
                    bam.close()
            raise
        return got

    for chrom, s, e, gid, _, strand in genes[: max_genes or None]:
        for rid, feat, cl in retry(one_gene, chrom, s, e, gid, strand, what=f"gene {gid}"):
            seen[rid] += 1
            if rid not in kept:
                kept[rid] = feat
                calls[rid] = cl
    if handle["bam"] is not None:
        with contextlib.suppress(OSError):
            handle["bam"].close()
    dup = {r for r, n in seen.items() if n > 1}
    return [v for r, v in kept.items() if r not in dup], {r: v for r, v in calls.items() if r not in dup}, rgs


def sample_sirv(unit, bam_url, sirv_fa, rgs, kit, max_sirv):
    tags = "pt,pa,ns,du,st,ch,mx,er,qs,RG"
    sub = ["--subsample", "0.25", "--subsample-seed", "1"] if kit == "RNA" else []
    with tempfile.TemporaryDirectory() as tmp:
        fq, sam = os.path.join(tmp, "u.fq"), os.path.join(tmp, "u.sam")
        view = subprocess.Popen(["samtools", "view", "-u", *sub, bam_url, "*"], stdout=subprocess.PIPE)
        with open(fq, "w") as out:
            fqp = subprocess.Popen(["samtools", "fastq", "-T", tags, "-"], stdin=view.stdout, stdout=subprocess.PIPE,
                                   text=True)
            n_lines = 0
            for line in fqp.stdout:
                if max_sirv and n_lines >= 4 * max_sirv:
                    break
                out.write(line)
                n_lines += 1
            fqp.stdout.close()
            if max_sirv:
                view.kill()
            fqp.wait()
            view.wait()
            # a broken stream must fail loudly: unmapped reads are in time order, so a silent
            # truncation would bias the spike-ins toward early run hours
            if not max_sirv and (view.returncode != 0 or fqp.returncode != 0):
                raise RuntimeError(f"unmapped-read stream failed (view {view.returncode}, fastq {fqp.returncode})")
        with open(sam, "w") as out:
            subprocess.run(["minimap2", "-y", "-ax", "splice", "-uf", "-k14", "--secondary=no", "-t", "4", sirv_fa, fq],
                           stdout=out, stderr=subprocess.DEVNULL, check=True)
        rows = []
        with pysam.AlignmentFile(sam, "r") as fh:
            for read in fh:
                if read.is_unmapped or read.is_secondary or read.is_supplementary or read.mapping_quality < 1:
                    continue
                if read.reference_name.startswith("ERCC"):
                    continue
                rows.append(features(read, rgs, unit, "sirv", read.reference_name))
    return rows, n_lines // 4


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("unit", choices=sorted(UNITS))
    ap.add_argument("genes")
    ap.add_argument("candidates")
    ap.add_argument("sirv_fa")
    ap.add_argument("outdir")
    ap.add_argument("--max-genes", type=int, default=0)
    # smoke tests only: unmapped reads are stored in basecalling order, so a cap samples one time window
    ap.add_argument("--max-sirv", type=int, default=0)
    a = ap.parse_args()
    kit = UNITS[a.unit][0]
    urls = unit_urls(a.unit)
    with open(a.genes) as fh:
        gids = [ln.split("\t")[3] for ln in fh]
    counts = retry(read_counts, urls["gene_counts"], what="gene_counts")
    total = sum(counts.get(g, 0.0) for g in gids)
    frac = min(1.0, TARGET[kit] * len(gids) / total) if total else 1.0
    print(f"{a.unit}: {len(gids)} genes, {total:.0f} expected reads, keep fraction {frac:.4f}", file=sys.stderr)
    cand = load_candidates(a.candidates)
    genes, sirv_fa, outdir = (os.path.abspath(p) for p in (a.genes, a.sirv_fa, a.outdir))
    # htslib saves a remote index as ./reads.bam.bai and may reuse a same-named local file, so every
    # unit opens its BAM from a fresh, empty working folder.
    here = os.getcwd()
    with tempfile.TemporaryDirectory() as work:
        os.chdir(work)
        try:
            rows, calls, rgs = sample_genes(a.unit, urls["bam"], genes, cand, frac, a.max_genes)
            print(f"{a.unit}: {len(rows)} gene reads", file=sys.stderr)
            sirv_rows, n_unmapped = retry(sample_sirv, a.unit, urls["bam"], sirv_fa, rgs, kit, a.max_sirv,
                                          what="unmapped reads")
            n_gene = len(rows)
            rows += sirv_rows
            print(f"{a.unit}: {sum(r['set'] == 'sirv' for r in rows)} SIRV reads", file=sys.stderr)
        finally:
            os.chdir(here)
    a.outdir = outdir
    os.makedirs(a.outdir, exist_ok=True)
    with open(os.path.join(a.outdir, f"{a.unit}.stats.json"), "w") as fh:
        json.dump({"unit": a.unit, "keep_fraction": frac, "gene_reads": n_gene, "unmapped_streamed": n_unmapped,
                   "sirv_reads": len(rows) - n_gene}, fh)
    with open(os.path.join(a.outdir, f"{a.unit}.reads.tsv"), "w") as fh:
        fh.write("\t".join(FIELDS) + "\n")
        fh.writelines("\t".join("NA" if r[k] is None else str(r[k]) for k in FIELDS) + "\n" for r in rows)
    with open(os.path.join(a.outdir, f"{a.unit}.m6a.tsv"), "w") as fh:
        fh.write("unit\tread_id\tsite\tcalled\n")
        for rid, cl in calls.items():
            fh.writelines(f"{a.unit}\t{rid}\t{site}\t{v}\n" for site, v in cl)


if __name__ == "__main__":
    main()
