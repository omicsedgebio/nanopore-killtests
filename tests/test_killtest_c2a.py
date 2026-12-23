import json

from killtest_c import extract as ex
from killtest_c2a import analyze as an


def write_counts(path, rows):
    with open(path, "w") as fh:
        fh.write("oligo\tpos\toffset\tbase\tcode\tvalid\tmodified\n")
        for o, p, off, code, v, m in rows:
            fh.write(f"{o}\t{p}\t{off}\tA\t{code}\t{v}\t{m}\n")


def test_verdict_kill_and_survive(tmp_path):
    for model, echo in (("v1", 300), ("v2", 10)):
        for target, (control, tcode) in an.TARGETS.items():
            pos = [("o1", 20, 0, tcode, 1000, 900), ("o1", 20, 1, "m", 1000, echo), ("o1", 20, -1, "19229", 1000, 400)]
            ctrl = [("o1", 20, 0, tcode, 1000, 10), ("o1", 20, 1, "m", 1000, 10), ("o1", 20, -1, "19229", 1000, 10)]
            write_counts(tmp_path / f"{model}.{target}.{target}.counts.tsv", pos)
            write_counts(tmp_path / f"{model}.{control}.{target}.counts.tsv", ctrl)
    an.main([str(tmp_path), str(tmp_path / "out")])
    r = json.loads((tmp_path / "out" / "results_C2a.json").read_text())
    # v2 echo excess is 0 pp for the decision codes; the large 2OmeG echo is ignored by design
    assert r["verdict"].startswith("KILL")
    assert abs(r["m6A"]["v1"]["E"] - 0.29) < 1e-9 and abs(r["m6A"]["v2"]["E"]) < 1e-9


def test_extract_read_id_filter(tmp_path):
    import pysam

    ref = "C" * 10 + "A" + "C" * 29
    (tmp_path / "ref.fa").write_text(f">o1\n{ref}\n")
    (tmp_path / "sites.bed").write_text("o1\t10\t11\t.\t0\t+\n")
    header = {"SQ": [{"SN": "o1", "LN": 40}]}
    with pysam.AlignmentFile(tmp_path / "in.bam", "wb", header=header) as out:
        for name, ml in (("r1", 250), ("r2", 5)):
            r = pysam.AlignedSegment(out.header)
            r.query_name, r.query_sequence, r.reference_id, r.reference_start = name, ref[:30], 0, 0
            r.cigarstring, r.mapping_quality, r.flag = "30M", 60, 0
            r.query_qualities = pysam.qualitystring_to_array("I" * 30)
            r.set_tag("MM", "A+a.,0;")
            r.set_tag("ML", [ml])
            out.write(r)
    (tmp_path / "ids.txt").write_text("r1\n")
    ex.main([str(tmp_path / f) for f in ("in.bam", "sites.bed", "ref.fa", "out.tsv", "ids.txt")])
    rows = [line.split("\t") for line in (tmp_path / "out.tsv").read_text().splitlines()[1:]]
    m6a = [r for r in rows if r[2] == "0" and r[4] == "a"][0]
    assert m6a[5] == "1" and m6a[6].strip() == "1"
