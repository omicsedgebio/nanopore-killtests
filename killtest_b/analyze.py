"""Kill test B, step 2: simulated mixtures, estimators and the locked verdict.

    python -m killtest_b.analyze COUNTS_DIR OUT_DIR

COUNTS_DIR holds {Inosine,control_A,pseU,control_U}.counts.tsv from extract.py.
Rules are in PROTOCOL_B.md; numbers here must match it.
"""

import hashlib
import json
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import isotonic_regression

from .extract import CATS

PAIRS = {"Inosine": "control_A", "pseU": "control_U"}
FRACS = np.round(np.arange(0, 1.01, 0.1), 1)
DEPTH = 200
REPS = 3
SEED = 20261223
N_TRAIN = 16
GRID = np.linspace(0, 1, 1001)
MIS = CATS.index("mis")
CANON = [0, 1, 2, 3]
MOD = [2, 3]


def load(path):
    rows = {}
    with open(path) as fh:
        next(fh)
        for line in fh:
            f = line.rstrip("\n").split("\t")
            rows[(f[0], int(f[1]))] = np.array([int(x) for x in f[2:]], dtype=np.int64)
    return rows


def split_oligos(oligos):
    order = sorted(set(oligos), key=lambda o: hashlib.sha1(o.encode()).hexdigest())
    return set(order[:N_TRAIN]), set(order[N_TRAIN:])


def b1(x):
    d = x[..., CANON].sum(-1)
    return np.where(d > 0, x[..., MOD].sum(-1) / np.maximum(d, 1), 0.0)


def b2(x):
    d = x[..., CANON].sum(-1) + x[..., MIS]
    return np.where(d > 0, (x[..., MOD].sum(-1) + x[..., MIS]) / np.maximum(d, 1), 0.0)


def simulate(sites, pos, ctrl, seed):
    """Return (site_index, f, counts) for every eligible site, fraction and replicate."""
    rng = np.random.default_rng(seed)
    idx, fs, xs = [], [], []
    for i, s in enumerate(sites):
        for f in FRACS:
            k = int(round(DEPTH * f))
            for _ in range(REPS):
                x = rng.multivariate_hypergeometric(pos[s], k) + rng.multivariate_hypergeometric(ctrl[s], DEPTH - k)
                idx.append(i)
                fs.append(f)
                xs.append(x)
    return np.array(idx), np.array(fs), np.array(xs)


class Isotonic:
    def __init__(self, x, y):
        o = np.argsort(x, kind="stable")
        xs, ys = x[o], y[o]
        ux, inv = np.unique(xs, return_inverse=True)
        uy = np.bincount(inv, weights=ys) / np.bincount(inv)
        w = np.bincount(inv).astype(float)
        self.x, self.y = ux, isotonic_regression(uy, weights=w).x

    def __call__(self, x):
        return np.interp(x, self.x, self.y)


def mixture_model(train_sites, pos, ctrl):
    p = sum(pos[s] for s in train_sites) + 0.5
    q = sum(ctrl[s] for s in train_sites) + 0.5
    return p / p.sum(), q / q.sum()


def mle(x, p, q):
    mix = np.log(np.outer(GRID, p) + np.outer(1 - GRID, q))  # grid × categories
    return GRID[np.argmax(x @ mix.T, axis=1)]


def evaluate(target, pos, ctrl):
    sites = sorted(set(pos) & set(ctrl))
    train_o, test_o = split_oligos(s[0] for s in sites)
    ok = [s for s in sites if pos[s].sum() >= DEPTH and ctrl[s].sum() >= DEPTH]
    train = [s for s in ok if s[0] in train_o]
    test = [s for s in ok if s[0] in test_o]

    mis_frac = np.array([pos[s][MIS] / pos[s].sum() for s in test])
    ctrl_mis = np.array([ctrl[s][MIS] / ctrl[s].sum() for s in test])

    _, ftr, xtr = simulate(train, pos, ctrl, SEED)
    _, fte, xte = simulate(test, pos, ctrl, SEED + 1)
    cal1, cal2 = Isotonic(b1(xtr), ftr), Isotonic(b2(xtr), ftr)
    p, q = mixture_model(train, pos, ctrl)
    est = {
        "B1_standard": b1(xte),
        "B2_count_miscalls": b2(xte),
        "B3_standard_calibrated": cal1(b1(xte)),
        "B4_count_miscalls_calibrated": cal2(b2(xte)),
        "N_miscall_aware": mle(xte, p, q),
    }
    mixed = fte > 0
    out = {"sites_total": len(sites), "sites_eligible_train": len(train), "sites_eligible_test": len(test),
           "miscall_fraction_positive": {"median": float(np.median(mis_frac)), "q25": float(np.quantile(mis_frac, .25)),
                                         "q75": float(np.quantile(mis_frac, .75))},
           "miscall_fraction_control_median": float(np.median(ctrl_mis)),
           "category_probs": {"modified": dict(zip(CATS, map(float, p), strict=True)),
                              "unmodified": dict(zip(CATS, map(float, q), strict=True))},
           "estimators": {}}
    for name, e in est.items():
        err = np.abs(e - fte)
        out["estimators"][name] = {
            "median_abs_error": float(np.median(err[mixed])),
            "mean_abs_error": float(np.mean(err[mixed])),
            "false_signal_at_0": float(np.mean(e[~mixed])),
            "median_estimate_by_f": {f"{f:.1f}": float(np.median(e[fte == f])) for f in FRACS},
        }
    base = [v for k, v in out["estimators"].items() if k.startswith("B")]
    n = out["estimators"]["N_miscall_aware"]
    best_mae = min(v["median_abs_error"] for v in base)
    best_fs = min(v["false_signal_at_0"] for v in base)
    gates = {
        "problem_present": out["miscall_fraction_positive"]["median"] >= 0.05,
        "accuracy": n["median_abs_error"] <= 0.70 * best_mae,
        "no_extra_false_signal": n["false_signal_at_0"] - best_fs <= 0.02,
    }
    out.update(best_baseline_mae=best_mae, ratio_N_to_best=(n["median_abs_error"] / best_mae) if best_mae > 0 else None,
               gates=gates, pass_=all(gates.values()))
    return out


def main(argv):
    counts_dir, out_dir = Path(argv[0]), Path(argv[1])
    out_dir.mkdir(parents=True, exist_ok=True)
    res = {}
    for target, control in PAIRS.items():
        res[target] = evaluate(target, load(counts_dir / f"{target}.counts.tsv"), load(counts_dir / f"{control}.counts.tsv"))
    passed = [t for t, r in res.items() if r["pass_"]]
    res = {"verdict": "PASS" if passed else "FAIL", "passed": passed, **res}
    (out_dir / "results_B.json").write_text(json.dumps(res, indent=1))
    for t in PAIRS:
        r = res[t]
        print(f"## {t}: {'PASS' if r['pass_'] else 'FAIL'}  gates={r['gates']}")
        print(f"miscall fraction in positive reads: median {r['miscall_fraction_positive']['median']:.3f}"
              f" (control {r['miscall_fraction_control_median']:.3f}); test sites {r['sites_eligible_test']}")
        for k, v in r["estimators"].items():
            print(f"  {k:30s} MAE {v['median_abs_error']:.3f}  false@0 {v['false_signal_at_0']:.3f}")
    print(f"VERDICT {res['verdict']}")


if __name__ == "__main__":
    main(sys.argv[1:])
