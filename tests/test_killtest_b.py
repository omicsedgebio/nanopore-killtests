import numpy as np
import pysam

from killtest_b import analyze as an
from killtest_b.extract import CATS, categorise


def make_read(seq, ref_start, cigar, mm=None, ml=None):
    header = pysam.AlignmentHeader.from_dict({"SQ": [{"SN": "o1", "LN": 200}]})
    r = pysam.AlignedSegment(header)
    r.query_name, r.query_sequence, r.reference_id, r.reference_start = "r", seq, 0, ref_start
    r.cigarstring, r.mapping_quality, r.flag = cigar, 60, 0
    r.query_qualities = pysam.qualitystring_to_array("I" * len(seq))
    if mm:
        r.set_tag("MM", mm)
        r.set_tag("ML", ml)
    return r


def test_categorise_canonical_miscall_and_deletion():
    # 25 nt read on ref 0..24; As at query 5 and 10 carry inosine probs.
    seq = "CCCCCACCCCACCCCGCCCCCCCCC"
    r = make_read(seq, 0, "25M", "A+17596.,0,0;", [250, 10])
    got = dict(categorise(r, [5, 10, 15], "Inosine"))
    assert got == {5: "c3", 10: "c0", 15: "mis"}
    d = make_read("CCCCCCCCCCCCCCCCCCC", 0, "10M1D9M")
    assert dict(categorise(d, [10], "Inosine")) == {10: "del"}
    # site too close to the read end is skipped
    assert dict(categorise(r, [22], "Inosine")) == {}


def counts_for(cats):
    return np.array([cats.get(c, 0) for c in CATS])


def fake_data(mis_share, n_oligos=32, sites=8, depth=1000, seed=0):
    rng = np.random.default_rng(seed)
    pos, ctrl = {}, {}
    for o in range(n_oligos):
        for s in range(sites):
            key = (f"oligo_{o:02d}", 20 + 9 * s)
            m = rng.binomial(depth, mis_share)
            pos[key] = counts_for({"c3": int((depth - m) * 0.8), "c0": (depth - m) - int((depth - m) * 0.8), "mis": m})
            ctrl[key] = counts_for({"c0": int(depth * 0.95), "c3": int(depth * 0.04), "mis": depth - int(depth * 0.95) - int(depth * 0.04)})
    return pos, ctrl


def test_problem_absent_fails_gate():
    pos, ctrl = fake_data(0.0)
    r = an.evaluate("Inosine", pos, ctrl)
    assert not r["gates"]["problem_present"] and not r["pass_"]


def test_mixture_estimator_recovers_fraction():
    pos, ctrl = fake_data(0.4)
    r = an.evaluate("Inosine", pos, ctrl)
    assert r["gates"]["problem_present"]
    n = r["estimators"]["N_miscall_aware"]
    assert n["median_abs_error"] < 0.05
    # the uncalibrated standard estimator under-counts at f = 1 because 40% of reads were miscalled away... not here,
    # it over-weights c0 instead: either way it must be clearly worse than the calibrated ones
    assert r["estimators"]["B1_standard"]["median_abs_error"] > r["estimators"]["B3_standard_calibrated"]["median_abs_error"]


def test_split_is_deterministic_and_half():
    oligos = [f"o{i}" for i in range(32)]
    a, b = an.split_oligos(oligos)
    assert len(a) == 16 and len(b) == 16 and not (a & b)
    assert an.split_oligos(reversed(oligos)) == (a, b)


def test_isotonic_is_monotone():
    x = np.array([0.1, 0.2, 0.2, 0.5, 0.9])
    y = np.array([0.0, 0.3, 0.1, 0.2, 1.0])
    f = an.Isotonic(x, y)
    v = f(np.linspace(0, 1, 50))
    assert np.all(np.diff(v) >= -1e-12)
