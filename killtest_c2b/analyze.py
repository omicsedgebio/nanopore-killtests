"""Kill test C2b, step 2: compare echo filters on human rRNA (PROTOCOL_C2b.md).

    python -m killtest_c2b.analyze COUNTS_DIR OUT_DIR

COUNTS_DIR holds <run>.counts.tsv files from killtest_c2b.extract (run names as on ENA,
e.g. Liver1_rep1, Stem2_rep3, HeLa1). Writes OUT_DIR/results_C2b.json and prints the verdict.

Reading of the protocol, where it needs one:
- Calls are made at every position with depth >= MIN_VALID (including positions that are
  not scored), so the rules and the neighbour features see every call. TP/FP/FN only count
  scored positions: depth >= MIN_VALID and not excluded.
- Training examples are the called, scored positions of the training contigs.
"""

import json
import statistics
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

from killtest_c2b import sites as st

TISSUES = {"Liver": "liver", "Stem": "iPSC", "HeLa": "HeLa"}
MIN_VALID = 100
CALL = 0.10
POS_PERCENT = 90
EXCLUDE_SITES = {("28S", 1521)}
UNMODELLED_PAD = 4
OFFSETS = [-4, -3, -2, -1, 1, 2, 3, 4]
BASES = "ACGT"
LAMBDA = 1.0
TRAIN, TEST = ("18S", "5.8S"), ("28S",)
PASS_MEDIAN, CLUSTER_GAP = 0.10, 2


def tissue_of(run):
    for prefix, tissue in TISSUES.items():
        if run.startswith(prefix):
            return tissue
    raise ValueError(f"unknown run name: {run}")


def load(counts_dir):
    """{tissue: {(contig, pos): {"base": b, "valid": n, "rates": {code: rate}}}}"""
    valid = defaultdict(lambda: defaultdict(int))
    mod = defaultdict(lambda: defaultdict(int))
    base = {}
    runs = defaultdict(list)
    for path in sorted(Path(counts_dir).glob("*.counts.tsv")):
        run = path.name.split(".")[0]
        t = tissue_of(run)
        runs[t].append(run)
        with open(path) as fh:
            next(fh)
            for line in fh:
                contig, pos, b, code, v, m = line.rstrip("\n").split("\t")
                key = (contig, int(pos))
                base[key] = b
                valid[t][(key, code)] += int(v)
                mod[t][(key, code)] += int(m)
    out = {}
    for t in valid:
        per = defaultdict(lambda: {"valid": 0, "rates": {}})
        for (key, code), v in valid[t].items():
            d = per[key]
            d["base"] = base[key]
            d["valid"] = max(d["valid"], v)
            d["rates"][code] = mod[t][(key, code)] / v if v else 0.0
        out[t] = dict(per)
    return out, {t: sorted(r) for t, r in runs.items()}


def truth(sites, pos_percent=POS_PERCENT):
    positives, excluded = set(), set()
    for contig, pos, m, pct in sites:
        if m in st.MODELLED:
            if pct >= pos_percent and (contig, pos) not in EXCLUDE_SITES:
                positives.add((contig, pos))
            else:
                excluded.add((contig, pos))
        else:
            for d in range(-UNMODELLED_PAD, UNMODELLED_PAD + 1):
                excluded.add((contig, pos + d))
    return positives, excluded


def calls(data, thr=CALL):
    """{(contig, pos): (strength, code)} for positions with depth >= MIN_VALID and strength >= thr."""
    out = {}
    for key, d in data.items():
        if d["valid"] < MIN_VALID or not d["rates"]:
            continue
        code, s = max(d["rates"].items(), key=lambda kv: (kv[1], kv[0]))
        if s >= thr:
            out[key] = (s, code)
    return out


def rule(called, gap):
    keep = set()
    for (contig, pos), (s, _c) in called.items():
        stronger = any(called.get((contig, pos + d), (-1,))[0] > s for d in range(-gap, gap + 1) if d)
        if not stronger:
            keep.add((contig, pos))
    return keep


def features(called, data, key, neighbours):
    s = called[key][0]
    row = [s] + [1.0 if data[key]["base"] == b else 0.0 for b in BASES]
    if neighbours:
        contig, pos = key
        for d in OFFSETS:
            ns = called.get((contig, pos + d), (0.0,))[0]
            row.append(ns)
        for d in OFFSETS:
            ns = called.get((contig, pos + d), (0.0,))[0]
            row.append(1.0 if ns > s else 0.0)
    return row


def fit_logistic(x, y, lam=LAMBDA, tol=1e-8, max_iter=100):
    """L2-penalised logistic regression by Newton-IRLS, balanced class weights; returns (mean, sd, beta)."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    mu, sd = x.mean(0), x.std(0)
    sd[sd == 0] = 1.0
    z = np.hstack([np.ones((len(x), 1)), (x - mu) / sd])
    n1 = y.sum()
    n0 = len(y) - n1
    w = np.where(y == 1, len(y) / (2 * max(n1, 1)), len(y) / (2 * max(n0, 1)))
    beta = np.zeros(z.shape[1])
    pen = np.full(z.shape[1], lam)
    pen[0] = 0.0
    for _ in range(max_iter):
        p = 1 / (1 + np.exp(-(z @ beta)))
        grad = z.T @ (w * (p - y)) + pen * beta
        hess = (z * (w * p * (1 - p))[:, None]).T @ z + np.diag(pen)
        step = np.linalg.solve(hess, grad)
        beta -= step
        if np.max(np.abs(step)) < tol:
            break
    return mu, sd, beta


def predict(model, x):
    mu, sd, beta = model
    z = np.hstack([np.ones((len(x), 1)), (np.asarray(x, float) - mu) / sd])
    return 1 / (1 + np.exp(-(z @ beta)))


def scored(data, excluded):
    return {k for k, d in data.items() if d["valid"] >= MIN_VALID and k not in excluded}


def f1(keep, positives, score_set, contigs):
    s = {k for k in score_set if k[0] in contigs}
    tp = len({k for k in keep if k in s and k in positives})
    fp = len({k for k in keep if k in s and k not in positives})
    fn = len({k for k in s if k in positives} - keep)
    f = 2 * tp / (2 * tp + fp + fn) if tp + fp + fn else 0.0
    prec = tp / (tp + fp) if tp + fp else 0.0
    rec = tp / (tp + fn) if tp + fn else 0.0
    return {"tp": tp, "fp": fp, "fn": fn, "f1": f, "precision": prec, "recall": rec}


def run(data_by_tissue, sites, train=TRAIN, test=TEST, thr=CALL, pos_percent=POS_PERCENT):
    positives, excluded = truth(sites, pos_percent)
    clustered = {(c, p) for c, p in positives
                 if any(o != (c, p) and o[0] == c and 0 < abs(o[1] - p) <= CLUSTER_GAP
                        for o in ((s[0], s[1]) for s in sites))}
    called = {t: calls(d, thr) for t, d in data_by_tissue.items()}
    score = {t: scored(d, excluded) for t, d in data_by_tissue.items()}
    models = {}
    for name, nb in (("L0", False), ("L", True)):
        x, y = [], []
        for t, c in called.items():
            for key in c:
                if key[0] in train and key in score[t]:
                    x.append(features(c, data_by_tissue[t], key, nb))
                    y.append(1 if key in positives else 0)
        models[name] = (fit_logistic(x, y), nb, len(y), int(sum(y)))
    out = {}
    for t, c in called.items():
        keeps = {"N": set(c), "H2": rule(c, 2), "H4": rule(c, 4)}
        for name, (model, nb, _n, _p) in models.items():
            keys = list(c)
            if keys:
                p = predict(model, [features(c, data_by_tissue[t], k, nb) for k in keys])
                keeps[name] = {k for k, pk in zip(keys, p, strict=True) if pk >= 0.5}
            else:
                keeps[name] = set()
        res = {f: f1(keep, positives, score[t], test) for f, keep in keeps.items()}
        for f, keep in keeps.items():
            cl = {k for k in clustered if k in score[t] and k[0] in test}
            res[f]["clustered_recall"] = len(cl & keep) / len(cl) if cl else None
            res[f]["codes"] = dict(sorted(
                ((code, sum(1 for k in keep if k[0] in test and k in score[t] and c[k][1] == code))
                 for code in {v[1] for v in c.values()}), key=lambda kv: -kv[1]))
        best_other = max(res[f]["f1"] for f in ("N", "H2", "H4", "L0"))
        res["delta_f1"] = res["L"]["f1"] - best_other
        res["n_scored_test"] = sum(1 for k in score[t] if k[0] in test)
        res["n_positive_test"] = sum(1 for k in score[t] if k[0] in test and k in positives)
        out[t] = res
    deltas = [out[t]["delta_f1"] for t in sorted(out)]
    verdict = "PASS" if deltas and statistics.median(deltas) >= PASS_MEDIAN and min(deltas) > 0 else "FAIL"
    return {"verdict": verdict, "median_delta_f1": statistics.median(deltas) if deltas else None,
            "training": {k: {"examples": v[2], "positives": v[3]} for k, v in models.items()},
            "tissues": out}


def main(argv):
    counts_dir, out_dir = argv[0], Path(argv[1])
    out_dir.mkdir(parents=True, exist_ok=True)
    data, runs = load(counts_dir)
    sites = st.load()
    primary = run(data, sites)
    sens = {
        "positives_ge_80": run(data, sites, pos_percent=80)["median_delta_f1"],
        "call_0.05": run(data, sites, thr=0.05)["median_delta_f1"],
        "call_0.20": run(data, sites, thr=0.20)["median_delta_f1"],
        "train_28S_test_18S": run(data, sites, train=("28S",), test=("18S",))["median_delta_f1"],
    }
    reads = {}
    for path in sorted(Path(counts_dir).glob("*.counts.tsv.reads.json")):
        reads[path.name.split(".")[0]] = json.loads(path.read_text())
    result = {"protocol": "PROTOCOL_C2b.md", "runs": runs, **primary,
              "sensitivity_median_delta_f1": sens, "reads": reads}
    (out_dir / "results_C2b.json").write_text(json.dumps(result, indent=1))
    for t, r in sorted(primary["tissues"].items()):
        f = {k: round(r[k]["f1"], 3) for k in ("N", "H2", "H4", "L0", "L")}
        cr = {k: (round(r[k]["clustered_recall"], 2) if r[k]["clustered_recall"] is not None else None)
              for k in ("H2", "L")}
        print(f"## {t}: F1 {f}  delta {r['delta_f1']:+.3f}  clustered recall {cr}  "
              f"(28S scored {r['n_scored_test']}, positives {r['n_positive_test']})")
    print(f"sensitivity (median delta F1): {sens}")
    print(f"VERDICT {primary['verdict']} (median delta F1 {primary['median_delta_f1']:+.3f})")


if __name__ == "__main__":
    main(sys.argv[1:])
