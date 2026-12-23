"""Kill test C, step 1: per-position modification call counts around truth sites.

For every truth site, offsets -4..+4, and every mod code Dorado reports for the
base there, count valid reads (canonical base called) and modified reads
(probability >= 0.5). See PROTOCOL_C.md.

    python -m killtest_c.extract BAM SITES.bed REF.fa OUT.tsv [READ_IDS.txt]
"""

import sys
from collections import defaultdict

import pysam

from killtest_b.extract import read_sites

OFFSETS = range(-4, 5)
COVER = 6
THRESH = 0.5
# canonical base as stored in the BAM -> mod codes (as strings)
CODES = {"A": ["a", "17596", "69426"], "C": ["m", "19228"], "G": ["19229"], "T": ["17802", "19227"]}


def mod_probs(read):
    """{(code, qpos): prob} for all codes in CODES."""
    out = {}
    for (base, _strand, code), calls in read.modified_bases.items():
        code = str(code)
        if code in CODES.get(base, ()):
            for q, ml in calls:
                out[(code, q)] = (ml + 0.5) / 256
    return out


def observe(read, positions, ref_seq):
    """Yield (site, offset, code, modified: bool) for valid reads only."""
    start, end = read.reference_start, read.reference_end
    wanted = [p for p in positions if p - COVER >= start and p + COVER < end]
    if not wanted:
        return
    ref2q = {r: q for q, r in read.get_aligned_pairs() if r is not None}
    probs = mod_probs(read)
    seq = read.query_sequence
    for p in wanted:
        for off in OFFSETS:
            r = p + off
            if not 0 <= r < len(ref_seq):
                continue
            base = ref_seq[r].upper().replace("U", "T")
            q = ref2q.get(r)
            if q is None or seq[q] != base:
                continue
            for code in CODES.get(base, ()):
                yield p, off, code, probs.get((code, q), 0.0) >= THRESH


def read_fasta(path):
    seqs, name = {}, None
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                name = line[1:].split()[0]
                seqs[name] = []
            elif name:
                seqs[name].append(line)
    return {k: "".join(v) for k, v in seqs.items()}


def count(bam_path, sites, ref, keep_ids=None):
    valid = defaultdict(int)
    mod = defaultdict(int)
    n = 0
    with pysam.AlignmentFile(bam_path, check_sq=False) as bam:
        for read in bam.fetch(until_eof=True):
            if read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_reverse:
                continue
            positions = sites.get(read.reference_name)
            if not positions or (keep_ids is not None and read.query_name not in keep_ids):
                continue
            n += 1
            for p, off, code, m in observe(read, positions, ref[read.reference_name]):
                key = (read.reference_name, p, off, code)
                valid[key] += 1
                mod[key] += m
    return valid, mod, n


def main(argv):
    bam, bed, fasta, out = argv[:4]
    keep_ids = None
    if len(argv) > 4:
        with open(argv[4]) as fh:
            keep_ids = {line.strip() for line in fh if line.strip()}
    sites, ref = read_sites(bed), read_fasta(fasta)
    valid, mod, n = count(bam, sites, ref, keep_ids)
    with open(out, "w") as fh:
        fh.write("oligo\tpos\toffset\tbase\tcode\tvalid\tmodified\n")
        for oligo, ps in sorted(sites.items()):
            for p in ps:
                for off in OFFSETS:
                    if not 0 <= p + off < len(ref[oligo]):
                        continue
                    base = ref[oligo][p + off].upper().replace("U", "T")
                    for code in CODES.get(base, ()):
                        k = (oligo, p, off, code)
                        fh.write(f"{oligo}\t{p}\t{off}\t{base}\t{code}\t{valid[k]}\t{mod[k]}\n")
    print(f"{bam}: {n} primary forward reads on truth oligos", file=sys.stderr)


if __name__ == "__main__":
    main(sys.argv[1:])
