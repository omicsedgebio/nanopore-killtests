"""Kill test B, step 1: per-site category counts from one BAM.

Streams the whole (unsorted) BAM once and, at every truth site, puts each
covering read in one of 7 categories (see PROTOCOL_B.md). Only counts leave
this script, so the output is tiny.

    python -m killtest_b.extract BAM SITES.bed TARGET OUT.tsv
"""

import sys
from collections import defaultdict

import pysam

CATS = ["c0", "c1", "c2", "c3", "mis", "sub", "del"]
TARGETS = {
    # target: (canonical base as stored in the BAM, ChEBI mod code, expected miscall)
    "Inosine": ("A", 17596, "G"),
    "pseU": ("T", 17802, "C"),
}
FLANK = 5


def read_sites(bed):
    sites = defaultdict(list)
    with open(bed) as fh:
        for line in fh:
            f = line.split("\t")
            sites[f[0]].append(int(f[1]))
    return {k: sorted(v) for k, v in sites.items()}


def prob_bin(p):
    return min(int(p * 4), 3)


def categorise(read, positions, target):
    """Yield (ref_pos, category) for each site this read covers with ±FLANK nt."""
    canon, code, miscall = TARGETS[target]
    start, end = read.reference_start, read.reference_end
    wanted = [p for p in positions if p - FLANK >= start and p + FLANK < end]
    if not wanted:
        return
    ref2q = {}
    for q, r in read.get_aligned_pairs():
        if r is not None:
            ref2q[r] = q
    probs = {}
    for key, calls in read.modified_bases.items():
        if key[0] == canon and key[2] == code:
            probs = {q: (ml + 0.5) / 256 for q, ml in calls}
            break
    seq = read.query_sequence
    for p in wanted:
        q = ref2q.get(p)
        if q is None:
            yield p, "del"
            continue
        b = seq[q]
        if b == canon:
            yield p, CATS[prob_bin(probs.get(q, 0.0))]
        elif b == miscall:
            yield p, "mis"
        else:
            yield p, "sub"


def count(bam_path, sites, target):
    counts = defaultdict(lambda: dict.fromkeys(CATS, 0))
    n = 0
    with pysam.AlignmentFile(bam_path, check_sq=False) as bam:
        for read in bam.fetch(until_eof=True):
            if read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_reverse:
                continue
            positions = sites.get(read.reference_name)
            if not positions:
                continue
            n += 1
            for p, cat in categorise(read, positions, target):
                counts[(read.reference_name, p)][cat] += 1
    return counts, n


def main(argv):
    bam, bed, target, out = argv
    sites = read_sites(bed)
    counts, n = count(bam, sites, target)
    with open(out, "w") as fh:
        fh.write("oligo\tpos\t" + "\t".join(CATS) + "\n")
        for oligo, ps in sorted(sites.items()):
            for p in ps:
                c = counts.get((oligo, p), dict.fromkeys(CATS, 0))
                fh.write(f"{oligo}\t{p}\t" + "\t".join(str(c[k]) for k in CATS) + "\n")
    print(f"{bam}: {n} primary forward reads on truth oligos", file=sys.stderr)


if __name__ == "__main__":
    main(sys.argv[1:])
