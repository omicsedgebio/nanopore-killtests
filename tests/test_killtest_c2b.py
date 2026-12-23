import pysam

from killtest_c2b import feasibility as fe
from killtest_c2b import reference as rf
from killtest_c2b import sites as st


def test_table_and_clusters():
    sites = st.load()
    assert len(sites) == 228
    assert len(st.clustered(sites)) == 62
    assert len(st.clustered(sites, max_gap=4)) == 97


def test_reference_check():
    sites = [("18S", 2, "Ψ", 100), ("18S", 3, "Am", 90), ("28S", 1, "Gm", 90)]
    seqs = rf.parse_fasta(">18S\nCTA\n>28S\nC\n")
    assert rf.check(seqs, sites) == 2


def test_select_is_deterministic():
    ids = [f"r{i}" for i in range(100)]
    assert fe.select(ids, 5) == fe.select(list(reversed(ids)), 5)
    assert len(fe.select(ids, 5)) == 5


def test_summarise_depth(tmp_path):
    seq = "T" * 40
    header = {"SQ": [{"SN": "18S", "LN": 40}]}
    with pysam.AlignmentFile(tmp_path / "in.bam", "wb", header=header) as out:
        for name, flag in (("r1", 0), ("r2", 16), ("r3", 4)):
            r = pysam.AlignedSegment(out.header)
            r.query_name, r.query_sequence, r.flag = name, seq, flag
            if flag != 4:
                r.reference_id, r.reference_start, r.cigarstring, r.mapping_quality = 0, 0, "40M", 60
            r.query_qualities = pysam.qualitystring_to_array("I" * 40)
            r.set_tag("MM", "A+a.,0;C+m.,0;G+19229.,0;T+17802.,0;")
            r.set_tag("ML", [200])
            out.write(r)
    res = fe.summarise(str(tmp_path / "in.bam"), {"18S": seq}, 30_000, 3, 3.0)
    assert res["subset_reads"] == 3 and res["mapped_forward"] == 1
    # 18S Ψ34 and Ψ36 are clustered sites covered by the one forward read
    assert res["subset_depth"]["18S:34"] == 1 and res["subset_depth"]["18S:36"] == 1
    assert res["gates"]["F1_reads"] and not res["gates"]["F2_mapped"]


def test_rule_drops_weaker_neighbour_only():
    from killtest_c2b import analyze as an

    called = {("28S", 10): (0.9, "17802"), ("28S", 11): (0.3, "19227"), ("28S", 14): (0.2, "a")}
    assert an.rule(called, 2) == {("28S", 10), ("28S", 14)}
    assert an.rule(called, 4) == {("28S", 10)}


def test_logistic_learns_separable_signal():
    import numpy as np

    from killtest_c2b import analyze as an

    x = [[0.1], [0.2], [0.15], [0.8], [0.9], [0.85]]
    y = [0, 0, 0, 1, 1, 1]
    p = an.predict(an.fit_logistic(x, y), np.array(x))
    assert all(p[:3] < 0.5) and all(p[3:] > 0.5)


def test_extract_counts_and_question_mode(tmp_path):
    from killtest_c2b import extract as ex

    ref = "AT" * 20
    (tmp_path / "ref.fa").write_text(f">18S\n{ref}\n")
    header = {"SQ": [{"SN": "18S", "LN": 40}]}
    with pysam.AlignmentFile(tmp_path / "in.bam", "wb", header=header) as out:
        for name, mm in (("r1", "A+a.,0;T+17802?,0;"), ("r2", "A+a.,0;T+17802.,0;")):
            r = pysam.AlignedSegment(out.header)
            r.query_name, r.query_sequence, r.flag = name, ref, 0
            r.reference_id, r.reference_start, r.cigarstring, r.mapping_quality = 0, 0, "40M", 60
            r.query_qualities = pysam.qualitystring_to_array("I" * 40)
            r.set_tag("MM", mm)
            r.set_tag("ML", [250, 250])
            out.write(r)
    ex.main([str(tmp_path / "in.bam"), str(tmp_path / "ref.fa"), str(tmp_path / "out.tsv")])
    rows = {(r[1], r[3]): (int(r[4]), int(r[5])) for r in
            (line.split("\t") for line in (tmp_path / "out.tsv").read_text().splitlines()[1:])}
    assert rows[("1", "a")] == (2, 2)            # first A called modified in both reads
    assert rows[("3", "a")] == (2, 0)            # implicit mode: other As count as canonical
    assert rows[("2", "17802")] == (2, 2)        # first T called in both reads
    assert rows[("4", "17802")] == (1, 0)        # '?' mode in r1: later Ts are skipped there


def test_end_to_end_neighbour_flagger_wins(tmp_path):
    """Synthetic rRNA: a real site's echo sits 2 nt after it, and some real sites have a real partner 1 nt after.

    Echo and partner have the same strength (0.4), so only the neighbour pattern separates them:
    H2 drops both, L0 (own strength only) cannot tell them apart, L can.
    """
    import json

    from killtest_c2b import analyze as an

    sites = []
    for contig in ("18S", "28S"):
        sites += [(contig, p, "Ψ", 100) for p in range(20, 800, 20)]
        sites += [(contig, p + 1, "Um", 100) for p in range(40, 800, 40)]
    pos = {(c, p) for c, p, _m, _x in sites}
    lead = {k for k in pos if (k[0], k[1] - 1) not in pos}

    def rate(c, p):
        if (c, p) in lead:
            return 900
        if (c, p) in pos or (c, p - 2) in pos:
            return 400
        return 5

    for run in ("Liver1_rep1", "Stem1_rep1", "HeLa1"):
        with open(tmp_path / f"{run}.counts.tsv", "w") as fh:
            fh.write("contig\tpos\tbase\tcode\tvalid\tmodified\n")
            for contig in ("18S", "28S"):
                for p in range(1, 820):
                    fh.write(f"{contig}\t{p}\tT\t17802\t1000\t{rate(contig, p)}\n")
    data, runs = an.load(tmp_path)
    assert runs == {"liver": ["Liver1_rep1"], "iPSC": ["Stem1_rep1"], "HeLa": ["HeLa1"]}
    r = an.run(data, sites)
    json.dumps(r)
    t = r["tissues"]["liver"]
    assert t["L"]["f1"] > max(t[k]["f1"] for k in ("N", "H2", "H4", "L0"))
    assert t["H2"]["clustered_recall"] < t["L"]["clustered_recall"]
    assert r["verdict"] == "PASS"
