"""Kill test C2b, step 1: per-position modification counts on human rRNA (PROTOCOL_C2b.md).

For every reference position where the read base equals the reference base, and every
modification code of that base: valid += 1, modified += 1 if probability >= 0.5.
Primary, forward, mapped, non-supplementary reads only.

    python -m killtest_c2b.extract BAM REF.fasta OUT.tsv [READ_IDS.txt]

Also writes OUT.tsv.reads.json with record counts per read ID.
"""

import json
import re
import sys
from collections import Counter, defaultdict

import pysam

from killtest_c.extract import CODES, THRESH
from killtest_c2b.reference import parse_fasta

MM_ENTRY = re.compile(r"([ACGTUN])([-+])([a-z]+|\d+)([.?]?)")


def skipped_codes(read):
    """Codes whose MM entry uses '?' mode: a missing probability there means 'not called', not 'canonical'."""
    if not read.has_tag("MM"):
        return set()
    out = set()
    for entry in str(read.get_tag("MM")).split(";"):
        m = MM_ENTRY.match(entry)
        if m and m.group(4) == "?":
            out.add(m.group(3))
    return out


def probs(read):
    out = {}
    for (base, _strand, code), calls in (read.modified_bases or {}).items():
        code = str(code)
        if code in CODES.get(base, ()):
            for q, ml in calls:
                out[(code, q)] = (ml + 0.5) / 256
    return out


def count(bam_path, ref, keep_ids=None):
    valid, mod = defaultdict(int), defaultdict(int)
    records = Counter()
    split = 0
    with pysam.AlignmentFile(bam_path, check_sq=False) as bam:
        for read in bam.fetch(until_eof=True):
            if read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_reverse:
                continue
            seq_ref = ref.get(read.reference_name)
            if seq_ref is None or (keep_ids is not None and read.query_name not in keep_ids):
                continue
            records[read.query_name] += 1
            split += read.has_tag("pi")
            p, skip, seq = probs(read), skipped_codes(read), read.query_sequence
            for q, r in read.get_aligned_pairs(matches_only=True):
                base = seq_ref[r]
                if seq[q] != base:
                    continue
                for code in CODES.get(base, ()):
                    pr = p.get((code, q))
                    if pr is None and code in skip:
                        continue
                    key = (read.reference_name, r + 1, code)
                    valid[key] += 1
                    mod[key] += (pr or 0.0) >= THRESH
    return valid, mod, records, split


def main(argv):
    bam, fasta, out = argv[:3]
    keep_ids = None
    if len(argv) > 3:
        with open(argv[3]) as fh:
            keep_ids = {line.strip() for line in fh if line.strip()}
    with open(fasta) as fh:
        ref = parse_fasta(fh.read())
    valid, mod, records, split = count(bam, ref, keep_ids)
    with open(out, "w") as fh:
        fh.write("contig\tpos\tbase\tcode\tvalid\tmodified\n")
        for contig, pos, code in sorted(valid):
            fh.write(f"{contig}\t{pos}\t{ref[contig][pos - 1]}\t{code}\t{valid[(contig, pos, code)]}\t{mod[(contig, pos, code)]}\n")
    per = Counter(records.values())
    with open(out + ".reads.json", "w") as fh:
        json.dump({"reads": len(records), "records": sum(records.values()), "split_children": split,
                   "records_per_read": {str(k): v for k, v in sorted(per.items())}}, fh)
    print(f"{bam}: {len(records)} reads, {sum(records.values())} primary forward records", file=sys.stderr)


if __name__ == "__main__":
    main(sys.argv[1:])
