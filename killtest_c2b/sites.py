"""Known human rRNA modification sites (Taoka et al. 2018, NAR 46:9289, Table 1).

The table is copied as printed, including two values above 100 (28S Am1521 = 109,
28S m3U4500 = 120) that look like typesetting errors; they are kept, not corrected.
Numbering: 18S NR_003286.4, 5.8S NR_003285.3, 28S NR_003287.1 (all 228 sites sit on
the expected parent base in these sequences; see killtest_c2b.reference).
"""

import csv
from pathlib import Path

TABLE = Path(__file__).with_name("sites_taoka2018.tsv")

# Parent (unmodified) base of each modification type, in DNA letters as in Dorado BAMs
PARENT = {"Ψ": "T", "Um": "T", "m3U": "T", "Ψm": "T", "m1acp3Ψ": "T",
          "Am": "A", "m6A": "A", "m62A": "A", "m1A": "A",
          "Cm": "C", "m5C": "C", "ac4C": "C",
          "Gm": "G", "m7G": "G"}
# Types that Dorado 2.2.0 RNA models can call
MODELLED = {"Ψ", "Am", "Cm", "Gm", "Um", "m6A", "m5C"}


def load(path=TABLE):
    with open(path, encoding="utf-8") as fh:
        return [(r["rrna"], int(r["position"]), r["modification"], int(r["percent"]))
                for r in csv.DictReader(fh, delimiter="\t")]


def clustered(sites, max_gap=2, min_percent=50):
    """Modelled sites >= min_percent modified with another known modified site within max_gap nt."""
    out = []
    for s in sites:
        if s[2] not in MODELLED or s[3] < min_percent:
            continue
        if any(o is not s and o[0] == s[0] and 0 < abs(o[1] - s[1]) <= max_gap for o in sites):
            out.append(s)
    return out
