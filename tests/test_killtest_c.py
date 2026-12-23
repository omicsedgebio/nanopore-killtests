import pysam

from killtest_c import analyze as an
from killtest_c.extract import observe


def test_observe_counts_codes_at_neighbours():
    header = pysam.AlignmentHeader.from_dict({"SQ": [{"SN": "o1", "LN": 40}]})
    ref = "CCCCCCCCCCACCCCCCCCC" + "C" * 20
    r = pysam.AlignedSegment(header)
    r.query_name, r.query_sequence, r.reference_id, r.reference_start = "r", ref[:30], 0, 0
    r.cigarstring, r.mapping_quality, r.flag = "30M", 60, 0
    r.query_qualities = pysam.qualitystring_to_array("I" * 30)
    # m5C high at query 11 (offset +1 from the A at 10); m6A high at the A
    r.set_tag("MM", "A+a.,0;C+m.,10;")
    r.set_tag("ML", [250, 240])
    got = {(off, code): m for _p, off, code, m in observe(r, [10], ref)}
    assert got[(0, "a")] is True and got[(0, "17596")] is False
    assert got[(1, "m")] is True and got[(-1, "m")] is False


def test_filters():
    calls = [(0, "a", 0.9), (1, "m", 0.3), (-2, "a", 0.15), (4, "m", 0.2)]
    h = an.filter_h(calls)
    assert (0, "a", 0.9) in h and (4, "m", 0.2) in h and len(h) == 2
    # learned ratio for an m5C echo one nt after a call: up to 0.5 of the anchor
    ratios = {(1, "m"): 0.5}
    lf = an.filter_l(calls, ratios)
    assert (1, "m", 0.3) not in lf and (0, "a", 0.9) in lf
    # a strong true call next to a weaker one survives the learned rule when its ratio is small
    lf2 = an.filter_l([(0, "a", 0.4), (1, "m", 0.6)], {(-1, "a"): 0.1, (1, "m"): 0.5})
    assert (0, "a", 0.4) in lf2


def test_score_excludes_cross_reactivity():
    s = an.score([[(0, "a", 0.9), (0, "17596", 0.5), (1, "m", 0.2)]], "a")
    assert s["tp"] == 1 and s["fp"] == 1 and s["fn"] == 0
