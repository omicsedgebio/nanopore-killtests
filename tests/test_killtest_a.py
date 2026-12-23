import json

import numpy as np
import pandas as pd
import pytest

from killtest_a import analyze
from killtest_a.common import UNITS, bh, body_speed, hash_unit
from killtest_a.sites import filter_lines, load_genes

FIELDS = ["unit", "read_id", "set", "feature", "pt", "pa_end", "ns", "du", "t_hours", "ch", "mx", "er", "qs",
          "qlen", "speed", "barcode", "flowcell"]


def test_hash_is_deterministic_and_uniform():
    vals = [hash_unit(f"read{i}") for i in range(20000)]
    assert hash_unit("read7") == hash_unit("read7")
    assert 0.48 < np.mean(vals) < 0.52
    assert min(vals) >= 0 and max(vals) < 1


def test_body_speed():
    # 1727 bases over (71976 - 8320) samples at 4 kHz = 15.914 s
    assert body_speed(1727, 71976, [1188, 4488, 8320, -1, -1]) == pytest.approx(1727 / 15.914, rel=1e-3)
    assert body_speed(500, 27690, [2616, -1, -1, -1, -1]) is None
    assert body_speed(500, 100, [1, 2, 200]) is None


def test_bh_matches_known_values():
    from scipy.stats import false_discovery_control

    p = [0.01, 0.04, 0.03, 0.2, 0.5, 0.001]
    assert bh(p) == pytest.approx(list(false_discovery_control(p)))


def test_sites_filter_strand_and_interval(tmp_path):
    bed = tmp_path / "g.bed"
    bed.write_text("chr1\t100\t200\tG1\t0\t+\nchr1\t150\t300\tG2\t0\t-\n")
    genes = load_genes(str(bed))
    line = "chr1\t{p}\t{q}\t{c}\t50\t{s}\t0\t0\t0\t{cov}\t10.0\t{k}\t0\t0\t0\t0\t0\t0\n"
    lines = [line.format(p=120, q=121, c="a", s="+", cov=50, k=5),   # keep
             line.format(p=120, q=121, c="a", s="-", cov=50, k=5),   # wrong strand for G1 / outside G2
             line.format(p=250, q=251, c="a", s="-", cov=50, k=5),   # keep (G2)
             line.format(p=120, q=121, c="17596", s="+", cov=50, k=5),  # not m6A
             line.format(p=130, q=131, c="a", s="+", cov=10, k=5)]   # low coverage
    rows = filter_lines(lines, genes)
    assert [(r[1], r[2]) for r in rows] == [(120, "+"), (250, "-")]


def _synthetic(tmp_path, barcode_shift: float, seed: int = 1):
    """10 units with gene + SIRV reads; optional poly(A) shift for barcode03 in both DRB flow cells."""
    rng = np.random.default_rng(seed)
    reads_dir, sites_dir = tmp_path / "reads", tmp_path / "sites"
    reads_dir.mkdir()
    sites_dir.mkdir()
    genes = [f"G{i}" for i in range(40)]
    for unit, (kit, rep, _d, name) in UNITS.items():
        bc = name if kit == "DRB" else "NA"
        shift = barcode_shift if bc == "barcode03" else 0.0
        rows = []
        n_per_gene = 200 if kit == "DRB" else 800
        for gi, g in enumerate(genes):
            base = 60 + gi
            for i in range(n_per_gene):
                rows.append([unit, f"{unit}_{g}_{i}", "gene", g, max(1, int(rng.normal(base + shift, 12))), 5000, 60000,
                             15.0, rng.uniform(0, 48), int(rng.integers(1, 2000)), int(rng.integers(1, 5)),
                             "signal_positive", 20.0, 1500, rng.normal(110, 10), bc, f"FC{kit}{rep}"])
        for i in range(1500 if kit == "DRB" else 6000):
            rows.append([unit, f"{unit}_s{i}", "sirv", "SIRV1", max(1, int(rng.normal(28 + shift, 6))), 5000, 30000,
                         7.0, rng.uniform(0, 48), int(rng.integers(1, 2000)), int(rng.integers(1, 5)),
                         "signal_positive", 20.0, 800, rng.normal(110, 10), bc, f"FC{kit}{rep}"])
        pd.DataFrame(rows, columns=FIELDS).to_csv(reads_dir / f"{unit}.reads.tsv", sep="\t", index=False)
        pd.DataFrame(columns=["unit", "read_id", "site", "called"]).to_csv(reads_dir / f"{unit}.m6a.tsv", sep="\t",
                                                                          index=False)
        n = 60
        k = rng.binomial(n, 0.3, size=100)
        pd.DataFrame({"chrom": "chr1", "pos": range(100), "strand": "+", "cov": n, "nmod": k}).to_csv(
            sites_dir / f"{unit}.sites.tsv", sep="\t", index=False)
    return str(reads_dir), str(sites_dir)


def _run(tmp_path, shift):
    r, s = _synthetic(tmp_path, shift)
    out = tmp_path / "out"
    import sys
    argv = sys.argv
    sys.argv = ["x", r, s, str(out)]
    try:
        analyze.main()
    finally:
        sys.argv = argv
    return json.loads((out / "results.json").read_text())


def test_null_data_fails(tmp_path):
    res = _run(tmp_path, 0.0)
    assert res["verdict"] == "FAIL"
    assert res["E1_gene_polyA"]["barcode"]["DRB"]["fraction"] < 0.10


def test_injected_barcode_shift_passes(tmp_path):
    res = _run(tmp_path, 8.0)
    assert res["verdict"] == "PASS"
    assert "E1_gene_polyA/barcode/DRB" in res["passed"]
    assert "E3_SIRV_polyA/barcode/DRB" in res["passed"]
    assert res["E3_SIRV_polyA"]["barcode"]["DRB"]["rep1"]["level"] == "barcode03"


def test_retry_recovers_from_transient_errors(monkeypatch):
    from killtest_a import sample

    monkeypatch.setattr(sample.time, "sleep", lambda s: None)
    calls = {"n": 0}

    def flaky():
        calls["n"] += 1
        if calls["n"] < 3:
            raise ConnectionResetError(104, "Connection reset by peer")
        return "ok"

    assert sample.retry(flaky, what="test") == "ok"
    assert calls["n"] == 3

    def always_fails():
        raise OSError("truncated file")

    with pytest.raises(OSError):
        sample.retry(always_fails, what="test")
