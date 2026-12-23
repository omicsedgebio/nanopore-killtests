"""Step 2: filter one ONT bedMethyl to m6A ('a') sites inside the selected genes.

Usage: zcat file.bedmethyl.gz | awk prefilter | python -m killtest_a.sites genes.bed out.tsv
Input lines: modkit bedMethyl (col 4 = mod code, col 6 = strand, col 10 = valid coverage,
col 12 = modified count). Keeps valid coverage >= 30 on the gene's strand.
Output: chrom, pos0, strand, valid_cov, n_mod
"""

from __future__ import annotations

import bisect
import sys
from collections import defaultdict

MIN_COV = 30


def load_genes(path: str) -> dict[tuple[str, str], list[tuple[int, int]]]:
    g: dict[tuple[str, str], list[tuple[int, int]]] = defaultdict(list)
    with open(path) as fh:
        for line in fh:
            c, s, e, _gid, _, st = line.rstrip("\n").split("\t")
            g[(c, st)].append((int(s), int(e)))
    for v in g.values():
        v.sort()
    return g


def inside(intervals: list[tuple[int, int]], starts: list[int], pos: int) -> bool:
    i = bisect.bisect_right(starts, pos) - 1
    # genes may overlap: scan back a few intervals
    for j in range(i, max(-1, i - 5), -1):
        s, e = intervals[j]
        if s <= pos < e:
            return True
    return False


def filter_lines(lines, genes) -> list[tuple[str, int, str, int, int]]:
    starts = {k: [s for s, _ in v] for k, v in genes.items()}
    out = []
    for line in lines:
        f = line.split("\t")
        if len(f) < 12 or f[3] != "a":
            continue
        cov = int(f[9])
        if cov < MIN_COV:
            continue
        key = (f[0], f[5])
        if key not in genes:
            continue
        pos = int(f[1])
        if inside(genes[key], starts[key], pos):
            out.append((f[0], pos, f[5], cov, int(f[11])))
    return out


def main() -> None:
    genes = load_genes(sys.argv[1])
    rows = filter_lines(sys.stdin, genes)
    with open(sys.argv[2], "w") as fh:
        fh.write("chrom\tpos\tstrand\tcov\tnmod\n")
        fh.writelines("\t".join(map(str, r)) + "\n" for r in rows)
    print(f"kept {len(rows)} m6A sites", file=sys.stderr)


if __name__ == "__main__":
    main()
