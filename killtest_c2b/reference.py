"""Fetch the human rRNA reference from NCBI and check it against the Taoka numbering.

    python -m killtest_c2b.reference OUT.fasta
"""

import hashlib
import sys
import time
import urllib.request

from killtest_c2b import sites as st

EFETCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&rettype=fasta&retmode=text&id="
# contig name -> (accession, sha256 of the upper-case sequence)
CONTIGS = {
    "18S": ("NR_003286.4", "0815878960d09fc21f5d11bb71bcdae09c52f246341e996e7679ba7d3cbd8c50"),
    "5.8S": ("NR_003285.3", "a2b865fecdfd4935b9bae65d94dabffeaaa4df42a6aef973fb9b63f6fae291af"),
    "28S": ("NR_003287.1", "b97d1ef79de062ffc7cf34b1fe7e3f7051557c986ee903e26f4abccc206117db"),
}


def parse_fasta(text):
    seqs, name = {}, None
    for line in text.splitlines():
        line = line.strip()
        if line.startswith(">"):
            name = line[1:].split()[0]
            seqs[name] = []
        elif name:
            seqs[name].append(line.upper())
    return {k: "".join(v) for k, v in seqs.items()}


def check(seqs, sites):
    """Number of sites whose reference base is the modification's parent base."""
    ok = 0
    for rrna, pos, mod, _pct in sites:
        s = seqs.get(rrna, "")
        if 0 < pos <= len(s) and s[pos - 1] == st.PARENT[mod]:
            ok += 1
    return ok


def fetch():
    seqs = {}
    for name, (acc, sha) in CONTIGS.items():
        for attempt in range(5):
            try:
                with urllib.request.urlopen(EFETCH + acc, timeout=60) as resp:
                    text = resp.read().decode()
                break
            except OSError:
                if attempt == 4:
                    raise
                time.sleep(10)
        seq = next(iter(parse_fasta(text).values()))
        got = hashlib.sha256(seq.encode()).hexdigest()
        if got != sha:
            raise SystemExit(f"{acc}: sequence changed (sha256 {got})")
        seqs[name] = seq
        time.sleep(1)
    return seqs


def main(argv):
    seqs = fetch()
    sites = st.load()
    ok = check(seqs, sites)
    with open(argv[0], "w") as fh:
        for name, seq in seqs.items():
            fh.write(f">{name}\n{seq}\n")
    print(f"reference: {ok}/{len(sites)} Taoka sites on the expected base")
    if ok != len(sites):
        raise SystemExit("coordinate check failed")


if __name__ == "__main__":
    main(sys.argv[1:])
