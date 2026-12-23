"""Pick the N primary, forward, mapped reads with the smallest sha1 of the read ID.

    python -m killtest_c2a.select_reads BAM N OUT.txt
"""

import hashlib
import heapq
import sys

import pysam


def select(bam_path, n):
    keyed = []
    with pysam.AlignmentFile(bam_path, check_sq=False) as bam:
        for r in bam.fetch(until_eof=True):
            if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_reverse:
                continue
            keyed.append((hashlib.sha1(r.query_name.encode()).hexdigest(), r.query_name))
    return [rid for _h, rid in heapq.nsmallest(n, set(keyed))]


def main(argv):
    bam, n, out = argv[0], int(argv[1]), argv[2]
    ids = select(bam, n)
    with open(out, "w") as fh:
        fh.write("\n".join(ids) + "\n")
    print(f"{bam}: kept {len(ids)} read IDs", file=sys.stderr)


if __name__ == "__main__":
    main(sys.argv[1:])
