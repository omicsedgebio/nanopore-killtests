"""Step 1: fix the gene set (PROTOCOL_A.md, Read sampling 1).

Usage: python -m killtest_a.genes <gencode.gtf.gz> <out genes.bed>
Reads DRB rep1 barcode01 gene_counts.tsv over HTTPS.
"""

from __future__ import annotations

import csv
import gzip
import io
import sys
import urllib.request

from .common import hash_unit, unit_urls

CHROMS = {f"chr{i}" for i in range(1, 23)} | {"chrX"}
MIN_READS, MAX_READS, MAX_GENES = 1000, 5000, 400


def read_counts(url: str) -> dict[str, float]:
    text = urllib.request.urlopen(url, timeout=120).read().decode()
    rows = csv.reader(io.StringIO(text), delimiter="\t")
    header = next(rows)
    col = len(header) - 1
    return {r[0]: float(r[col]) for r in rows if r and r[0].startswith("ENSG")}


def gene_coords(gtf_gz: str) -> dict[str, tuple[str, int, int, str]]:
    out = {}
    with gzip.open(gtf_gz, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.split("\t", 9)
            if f[2] != "gene":
                continue
            gid = f[8].split('gene_id "', 1)[1].split('"', 1)[0]
            out[gid] = (f[0], int(f[3]) - 1, int(f[4]), f[6])
    return out


def select(counts: dict[str, float], coords: dict[str, tuple[str, int, int, str]]) -> list[str]:
    ok = [g for g, c in counts.items() if MIN_READS <= c <= MAX_READS and g in coords and coords[g][0] in CHROMS]
    ok.sort(key=hash_unit)
    return sorted(ok[:MAX_GENES])


def main() -> None:
    gtf, out = sys.argv[1], sys.argv[2]
    counts = read_counts(unit_urls("DRB1_bc01")["gene_counts"])
    coords = gene_coords(gtf)
    genes = select(counts, coords)
    with open(out, "w") as fh:
        for g in sorted(genes, key=lambda g: (coords[g][0], coords[g][1])):
            c, s, e, st = coords[g]
            fh.write(f"{c}\t{s}\t{e}\t{g}\t0\t{st}\n")
    print(f"selected {len(genes)} genes", file=sys.stderr)


if __name__ == "__main__":
    main()
