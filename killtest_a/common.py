"""Shared constants and small helpers for kill test A (see PROTOCOL_A.md)."""

from __future__ import annotations

import hashlib
from datetime import datetime

BASE = "https://ont-open-data.s3.amazonaws.com/UHRR_HG002_2026.06/analysis/dRNA/SUP/UHRR"
GTF_URL = "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_49/gencode.v49.basic.annotation.gtf.gz"
SIRV_ZIP = "https://www.lexogen.com/wp-content/uploads/2021/06/SIRV_Set4_Norm_Sequences_20210507.zip"
SAMPLE_RATE_HZ = 4000  # RNA004: ns / du = 4000 (checked on public reads)

# unit -> (kit, replicate, sample directory under BASE, sample name)
UNITS: dict[str, tuple[str, int, str, str]] = {}
for rep in (1, 2):
    for bc in ("01", "02", "03", "04"):
        UNITS[f"DRB{rep}_bc{bc}"] = ("DRB", rep, f"DRB004_24/UHRR_DRB004_24_PolyA_{rep}/samples/barcode{bc}", f"barcode{bc}")
    UNITS[f"RNA{rep}"] = ("RNA", rep, f"RNA004/UHRR_RNA004_PolyA_{rep}/samples/UHRR_RNA004_PolyA_{rep}", f"UHRR_RNA004_PolyA_{rep}")


def unit_urls(unit: str) -> dict[str, str]:
    _, _, d, name = UNITS[unit]
    root = f"{BASE}/{d}"
    bam = f"{root}/alignment/reads.bam"
    return {
        "bam": f"{bam}##idx##{bam}.bai",  # explicit index: htslib caches indexes by file name only
        "bedmethyl": f"{root}/mods/{name}.mods.bedmethyl.gz",
        "gene_counts": f"{root}/gene_counts.tsv",
    }


def hash_unit(text: str) -> float:
    """Deterministic value in [0, 1) from sha1(text)."""
    return int(hashlib.sha1(text.encode()).hexdigest()[:15], 16) / 16**15


def parse_time(s: str) -> float:
    """ISO time (as in the BAM st tag / RG DS) -> POSIX seconds."""
    return datetime.fromisoformat(s.replace("Z", "+00:00")).timestamp()


def body_speed(qlen: int, ns: int, pa: list[int] | None) -> float | None:
    """Bases per second over the transcript body (signal after the poly(A) end).

    pa = [anchor, polyA_start, polyA_end, ...] in raw-signal samples; -1 when absent.
    """
    if not pa or len(pa) < 3 or pa[2] <= 0 or ns <= pa[2] or qlen <= 0:
        return None
    secs = (ns - pa[2]) / SAMPLE_RATE_HZ
    return qlen / secs if secs > 0 else None


def bh(pvals: list[float]) -> list[float]:
    """Benjamini-Hochberg q-values (same order as input)."""
    n = len(pvals)
    if n == 0:
        return []
    order = sorted(range(n), key=lambda i: pvals[i])
    q = [0.0] * n
    prev = 1.0
    for rank in range(n, 0, -1):
        i = order[rank - 1]
        prev = min(prev, pvals[i] * n / rank)
        q[i] = prev
    return q
