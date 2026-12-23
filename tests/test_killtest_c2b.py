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
