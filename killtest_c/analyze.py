"""Kill test C, step 2: neighbour false-call excess and flagger comparison.

    python -m killtest_c.analyze COUNTS_DIR OUT_DIR

COUNTS_DIR holds <sample>.<target>.counts.tsv from extract.py, where sample is
the target itself or its control. Rules are in PROTOCOL_C.md.
"""

import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

from killtest_b.analyze import split_oligos

TARGETS = {"m6A": ("control_A", "a"), "Inosine": ("control_A", "17596"), "m5C": ("control_C", "m"), "pseU": ("control_U", "17802")}
FRACS = (0.25, 0.5, 1.0)
DEPTH, REPS, SEED = 200, 3, 20261224
MIN_VALID, CALL = 50, 0.10
EXCESS = 0.02
F1_GAIN = 0.10
WINDOW = 2


def load(path):
    rows = {}
    with open(path) as fh:
        next(fh)
        for line in fh:
            o, p, off, _base, code, v, m = line.rstrip("\n").split("\t")
            rows[(o, int(p), int(off), code)] = (int(v), int(m))
    return rows


def excess_table(pos, ctrl, oligos):
    """Pooled positive-minus-control call rate by (code, offset)."""
    agg = defaultdict(lambda: [0, 0, 0, 0])
    for k, (v, m) in pos.items():
        if k[0] not in oligos or k not in ctrl:
            continue
        a = agg[(k[3], k[2])]
        a[0] += v
        a[1] += m
        a[2] += ctrl[k][0]
        a[3] += ctrl[k][1]
    out = {}
    for (code, off), (v, m, cv, cm) in agg.items():
        if v and cv:
            out[(code, off)] = {"pos": m / v, "ctrl": cm / cv, "excess": m / v - cm / cv, "n_pos": v, "n_ctrl": cv}
    return out


def windows(pos, ctrl, oligos):
    """{(oligo, site): [(offset, code, r_pos, r_ctrl)]} for positions with enough valid reads."""
    w = defaultdict(list)
    for k, (v, m) in pos.items():
        if k[0] not in oligos or k not in ctrl:
            continue
        cv, cm = ctrl[k]
        if v >= MIN_VALID and cv >= MIN_VALID:
            w[(k[0], k[1])].append((k[2], k[3], m / v, cm / cv))
    return w


def learn_ratios(train_w, target_code):
    ratios = defaultdict(list)
    for entries in train_w.values():
        true = [e for e in entries if e[0] == 0 and e[1] == target_code]
        if not true or true[0][2] <= 0:
            continue
        t = true[0][2]
        for off, code, rp, _ in entries:
            if off != 0:
                ratios[(off, code)].append(rp / t)
    return {k: float(np.quantile(v, 0.95)) for k, v in ratios.items()}


def filter_h(calls):
    keep = []
    for i, (off, code, rate) in enumerate(calls):
        stronger = any(abs(o2 - off) <= WINDOW and r2 > rate for j, (o2, _c2, r2) in enumerate(calls) if j != i)
        if not stronger:
            keep.append((off, code, rate))
    return keep


def filter_l(calls, ratios):
    keep = []
    for i, (off, code, rate) in enumerate(calls):
        echo = False
        for j, (o2, _c2, r2) in enumerate(calls):
            d = off - o2
            if j == i or abs(d) > WINDOW or d == 0:
                continue
            k = ratios.get((d, code))
            echo = r2 > rate if k is None else rate <= k * r2  # no learned ratio: fall back to the simple rule
            if echo:
                break
        if not echo:
            keep.append((off, code, rate))
    return keep


def score(kept_sets, target_code):
    tp = fp = fn = 0
    for kept in kept_sets:
        scored = [(o, c) for o, c, _ in kept if not (o == 0 and c != target_code)]
        hit = (0, target_code) in scored
        tp += hit
        fn += not hit
        fp += sum(1 for o, _c in scored if o != 0)
    prec = tp / (tp + fp) if tp + fp else 0.0
    rec = tp / (tp + fn) if tp + fn else 0.0
    f1 = 2 * prec * rec / (prec + rec) if prec + rec else 0.0
    return {"f1": f1, "precision": prec, "recall": rec, "tp": tp, "fp": fp, "fn": fn}


def evaluate(target, pos, ctrl):
    _control, tcode = TARGETS[target]
    train_o, test_o = split_oligos({k[0] for k in pos})
    ex = excess_table(pos, ctrl, test_o)
    near = {f"{code}@{d}": max(ex[(code, -d)]["excess"] if (code, -d) in ex else -1, ex[(code, d)]["excess"] if (code, d) in ex else -1)
            for code in {c for c, _ in ex} for d in (1, 2)}
    pooled = {}
    for code in {c for c, _ in ex}:
        for d in (1, 2):
            v = sum(ex[(code, s * d)]["n_pos"] for s in (-1, 1) if (code, s * d) in ex)
            cv = sum(ex[(code, s * d)]["n_ctrl"] for s in (-1, 1) if (code, s * d) in ex)
            if v and cv:
                m = sum(ex[(code, s * d)]["pos"] * ex[(code, s * d)]["n_pos"] for s in (-1, 1) if (code, s * d) in ex)
                cm = sum(ex[(code, s * d)]["ctrl"] * ex[(code, s * d)]["n_ctrl"] for s in (-1, 1) if (code, s * d) in ex)
                pooled[f"{code}@d{d}"] = m / v - cm / cv
    problem = any(v >= EXCESS for v in pooled.values())

    ratios = learn_ratios(windows(pos, ctrl, train_o), tcode)
    test_w = windows(pos, ctrl, test_o)
    rng = np.random.default_rng(SEED)
    sets = {"none": [], "H": [], "L": []}
    for key in sorted(test_w):
        entries = test_w[key]
        for f in FRACS:
            for _ in range(REPS):
                calls = []
                for off, code, rp, rc in entries:
                    rate = rng.binomial(DEPTH, f * rp + (1 - f) * rc) / DEPTH
                    if rate >= CALL:
                        calls.append((off, code, rate))
                sets["none"].append(calls)
                sets["H"].append(filter_h(calls))
                sets["L"].append(filter_l(calls, ratios))
    scores = {k: score(v, tcode) for k, v in sets.items()}
    gain = scores["L"]["f1"] - scores["H"]["f1"]
    return {
        "excess_by_code_offset": {f"{c}@{o:+d}": v for (c, o), v in sorted(ex.items(), key=lambda x: (x[0][0], x[0][1]))},
        "pooled_excess_d1_d2": pooled,
        "max_excess_one_side": near,
        "problem_present": problem,
        "learned_ratios_q95": {f"{c}@{o:+d}": v for (o, c), v in sorted(ratios.items())},
        "test_sites": len(test_w),
        "scores": scores,
        "f1_gain_L_over_H": gain,
        "flagger_better": gain >= F1_GAIN,
    }


def main(argv):
    counts_dir, out_dir = Path(argv[0]), Path(argv[1])
    out_dir.mkdir(parents=True, exist_ok=True)
    res = {}
    for target, (control, _code) in TARGETS.items():
        res[target] = evaluate(target, load(counts_dir / f"{target}.{target}.counts.tsv"),
                               load(counts_dir / f"{control}.{target}.counts.tsv"))
    problem = any(r["problem_present"] for r in res.values())
    better = [t for t, r in res.items() if r["flagger_better"]]
    verdict = "PASS" if problem and better else "FAIL"
    out = {"verdict": verdict, "problem_present_any": problem, "flagger_better_targets": better, **res}
    (out_dir / "results_C.json").write_text(json.dumps(out, indent=1))
    for t, r in res.items():
        top = sorted(r["pooled_excess_d1_d2"].items(), key=lambda x: -x[1])[:4]
        print(f"## {t}: problem={r['problem_present']} top excess {[(k, round(v, 4)) for k, v in top]}")
        for k, s in r["scores"].items():
            print(f"  {k:5s} F1 {s['f1']:.3f} P {s['precision']:.3f} R {s['recall']:.3f} (tp {s['tp']} fp {s['fp']} fn {s['fn']})")
        print(f"  F1 gain L-H {r['f1_gain_L_over_H']:+.3f}")
    print(f"VERDICT {verdict}")


if __name__ == "__main__":
    main(sys.argv[1:])
