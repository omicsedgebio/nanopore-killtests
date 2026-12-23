"""Feasibility summary for kill test C2b (no modification rates are computed).

    python -m killtest_c2b.feasibility select POD5_IDS.txt N OUT_IDS.txt
    python -m killtest_c2b.feasibility summarise BAM REF.fasta TOTAL_READS SUBSET_N SECONDS OUT.json

The gates are fixed in FEASIBILITY_C2b.md before the notebook is run.
"""

import hashlib
import heapq
import json
import sys

import pysam

from killtest_c2b import reference as rf
from killtest_c2b import sites as st

MIN_READS = 10_000
MIN_MAPPED = 0.50
DEPTH = 200
SITE_SHARE = 0.80
MAX_HOURS = 9.0
MIN_TAGGED = 0.95


def select(ids, n):
    keyed = {(hashlib.sha1(i.encode()).hexdigest(), i) for i in ids if i}
    return [i for _h, i in heapq.nsmallest(n, keyed)]


def summarise(bam_path, seqs, total_reads, subset_n, seconds):
    sites = st.load()
    targets = st.clustered(sites)
    want = {}
    for rrna, pos, _m, _p in targets:
        want.setdefault(rrna, set()).add(pos - 1)
    depth = {(r, p + 1): 0 for r, ps in want.items() for p in ps}
    n = mapped = tagged = 0
    per_contig = {}
    with pysam.AlignmentFile(bam_path, check_sq=False) as bam:
        for read in bam.fetch(until_eof=True):
            if read.is_secondary or read.is_supplementary:
                continue
            n += 1
            if read.is_unmapped or read.is_reverse or read.reference_name not in seqs:
                continue
            mapped += 1
            per_contig[read.reference_name] = per_contig.get(read.reference_name, 0) + 1
            if {k[0] for k in read.modified_bases or {}} >= {"A", "C", "G", "T"}:
                tagged += 1
            ps = want.get(read.reference_name)
            if ps:
                for p in set(read.get_reference_positions()) & ps:
                    depth[(read.reference_name, p + 1)] += 1
    scale = total_reads / max(subset_n, 1)
    projected = sorted(d * scale for d in depth.values())
    share = sum(1 for d in projected if d >= DEPTH) / max(len(projected), 1)
    # reads needed so that SITE_SHARE of the clustered sites reach DEPTH
    p = sorted(d / max(n, 1) for d in depth.values())
    p_q = p[int((1 - SITE_SHARE) * len(p))] if p else 0
    reads_needed = DEPTH / p_q if p_q else float("inf")
    sec_per_read = seconds / max(n, 1)
    hours_needed = reads_needed * sec_per_read / 3600
    gates = {
        "F1_reads": total_reads >= MIN_READS,
        "F2_mapped": n > 0 and mapped / n >= MIN_MAPPED,
        "F3_coordinates": rf.check(seqs, sites) == len(sites),
        "F4_depth": share >= SITE_SHARE,
        "F5_time": hours_needed <= MAX_HOURS,
        "F6_mod_tags": mapped > 0 and tagged / mapped >= MIN_TAGGED,
    }
    return {
        "total_reads_in_run": total_reads, "subset_reads": n, "mapped_forward": mapped,
        "mapped_share": mapped / n if n else 0, "per_contig": per_contig,
        "reads_with_all_four_mod_bases": tagged, "clustered_sites": len(depth),
        "subset_depth": {f"{r}:{p}": d for (r, p), d in sorted(depth.items())},
        "projected_full_run_share_at_depth": share,
        "reads_needed_for_depth": reads_needed, "seconds_per_read": sec_per_read,
        "hours_needed_on_this_gpu": hours_needed,
        "gates": gates, "feasible": all(gates.values()),
    }


def main(argv):
    if argv[0] == "select":
        with open(argv[1]) as fh:
            ids = [line.strip() for line in fh]
        keep = select(ids, int(argv[2]))
        with open(argv[3], "w") as fh:
            fh.write("\n".join(keep) + "\n")
        print(f"selected {len(keep)} of {len(ids)} read IDs", file=sys.stderr)
        return
    bam, ref, total, subset, seconds, out = argv[1:7]
    with open(ref) as fh:
        seqs = rf.parse_fasta(fh.read())
    res = summarise(bam, seqs, int(total), int(subset), float(seconds))
    with open(out, "w") as fh:
        json.dump(res, fh, indent=1)
    for k, v in res["gates"].items():
        print(f"{k}: {'pass' if v else 'FAIL'}")
    print(f"mapped {res['mapped_share']:.1%}; projected share of clustered sites at depth {DEPTH}: "
          f"{res['projected_full_run_share_at_depth']:.1%}; {res['hours_needed_on_this_gpu']:.1f} h needed")
    print("FEASIBLE" if res["feasible"] else "NOT FEASIBLE")


if __name__ == "__main__":
    main(sys.argv[1:])
