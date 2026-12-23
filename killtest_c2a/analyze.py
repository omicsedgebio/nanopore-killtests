"""Kill test C2a: echo excess with v1 vs v2 modification models on the same reads.

    python -m killtest_c2a.analyze COUNTS_DIR OUT_DIR

COUNTS_DIR holds <model>.<sample>.<target>.counts.tsv (model = v1 or v2) from
killtest_c.extract. Rules are in PROTOCOL_C2a.md.
"""

import json
import sys
from pathlib import Path

from killtest_c.analyze import TARGETS, excess_table, load

DECISION_CODES = {"a", "17596", "69426", "m", "19228", "17802", "19227"}  # 2OmeG (19229) model unchanged
THRESH = 0.02


def summarise(pos, ctrl, tcode):
    oligos = {k[0] for k in pos}
    ex = excess_table(pos, ctrl, oligos)
    pooled = {}
    for code in {c for c, _ in ex}:
        for d in (1, 2):
            parts = [ex[(code, s * d)] for s in (-1, 1) if (code, s * d) in ex]
            v = sum(p["n_pos"] for p in parts)
            cv = sum(p["n_ctrl"] for p in parts)
            if v and cv:
                pooled[(code, d)] = sum(p["pos"] * p["n_pos"] for p in parts) / v - sum(p["ctrl"] * p["n_ctrl"] for p in parts) / cv
    decision = {k: v for k, v in pooled.items() if k[0] in DECISION_CODES}
    worst = max(decision.items(), key=lambda kv: kv[1])
    true = ex.get((tcode, 0))
    return {
        "E": worst[1],
        "E_at": f"{worst[0][0]}@d{worst[0][1]}",
        "pooled_excess": {f"{c}@d{d}": v for (c, d), v in sorted(pooled.items())},
        "excess_by_code_offset": {f"{c}@{o:+d}": v for (c, o), v in sorted(ex.items())},
        "true_site_excess": true["excess"] if true else None,
        "n_valid_true_site_pos": true["n_pos"] if true else 0,
    }


def main(argv):
    counts_dir, out_dir = Path(argv[0]), Path(argv[1])
    out_dir.mkdir(parents=True, exist_ok=True)
    res = {}
    for target, (control, tcode) in TARGETS.items():
        res[target] = {}
        for model in ("v1", "v2"):
            pos = load(counts_dir / f"{model}.{target}.{target}.counts.tsv")
            ctrl = load(counts_dir / f"{model}.{control}.{target}.counts.tsv")
            res[target][model] = summarise(pos, ctrl, tcode)
        v1, v2 = res[target]["v1"], res[target]["v2"]
        res[target]["sensitivity_drop"] = (v1["true_site_excess"] - v2["true_site_excess"]) if v1["true_site_excess"] is not None else None
    fixed = all(res[t]["v2"]["E"] < THRESH for t in TARGETS)
    out = {"verdict": "KILL (v2 fixed it)" if fixed else "SURVIVES (echoes persist in v2)", **res}
    (out_dir / "results_C2a.json").write_text(json.dumps(out, indent=1))
    for t in TARGETS:
        v1, v2 = res[t]["v1"], res[t]["v2"]
        print(f"## {t}: E v1 {v1['E'] * 100:.1f} pp ({v1['E_at']})  ->  v2 {v2['E'] * 100:.1f} pp ({v2['E_at']});"
              f" true-site excess v1 {v1['true_site_excess'] * 100:.1f} v2 {v2['true_site_excess'] * 100:.1f}")
    print(f"VERDICT {out['verdict']}")


if __name__ == "__main__":
    main(sys.argv[1:])
