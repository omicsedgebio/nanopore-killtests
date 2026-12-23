"""Step 4: apply the locked pass rules of PROTOCOL_A.md and write the verdict.

Usage: python -m killtest_a.analyze READS_DIR SITES_DIR OUT_DIR
READS_DIR holds <unit>.reads.tsv and <unit>.m6a.tsv; SITES_DIR holds <unit>.sites.tsv.
"""

from __future__ import annotations

import glob
import json
import os
import sys

import numpy as np
import pandas as pd
from scipy import stats

from .common import bh

EFFECT_NT, EFFECT_PP, MIN_GENE_READS, MIN_SITE_READS, MIN_SIRV, FRAC_PASS = 5.0, 5.0, 50, 30, 200, 0.10
RNG = np.random.default_rng(20261222)

FLOWCELL_PAIRS = {"DRB": [("DRB", 1), ("DRB", 2)], "RNA": [("RNA", 1), ("RNA", 2)]}


# ---------- loading ----------
def load(reads_dir: str):
    reads = pd.concat([pd.read_csv(f, sep="\t", na_values="NA") for f in sorted(glob.glob(f"{reads_dir}/*.reads.tsv"))])
    reads["kit"] = reads["unit"].str[:3]
    reads["rep"] = reads["unit"].str[3].astype(int)
    m6a = [pd.read_csv(f, sep="\t") for f in sorted(glob.glob(f"{reads_dir}/*.m6a.tsv"))]
    m6a = pd.concat(m6a) if m6a else pd.DataFrame(columns=["unit", "read_id", "site", "called"])
    return reads, m6a


def add_tertiles(reads: pd.DataFrame) -> pd.DataFrame:
    """Time and speed thirds, cut on each flow cell's gene reads (Deviation 1)."""
    reads = reads.copy()
    reads["time3"] = pd.NA
    reads["speed3"] = pd.NA
    for (_kit, _rep), idx in reads.groupby(["kit", "rep"]).groups.items():
        sub = reads.loc[idx]
        g = sub[sub["set"] == "gene"]
        for col, out in (("t_hours", "time3"), ("speed", "speed3")):
            vals = g[col].dropna()
            if len(vals) < 3:
                continue
            lo, hi = np.quantile(vals, [1 / 3, 2 / 3])
            v = sub[col]
            lab = np.where(v <= lo, "low", np.where(v > hi, "high", "mid"))
            lab = np.where(v.isna(), None, lab)
            reads.loc[idx, out] = lab
    return reads


# ---------- generic effect machinery ----------
def level_effect(groups: dict[str, np.ndarray], two_level: tuple[str, str] | None):
    """Return (effect, extreme_level). Two-level: median(b) - median(a). Multi: largest |level - rest|."""
    if two_level:
        a, b = two_level
        return float(np.median(groups[b]) - np.median(groups[a])), b
    best, lvl = 0.0, None
    for k, v in groups.items():
        rest = np.concatenate([groups[j] for j in groups if j != k])
        d = float(np.median(v) - np.median(rest))
        if lvl is None or abs(d) > abs(best):
            best, lvl = d, k
    return best, lvl


def continuous_test(groups: dict[str, np.ndarray], two_level) -> float:
    if two_level:
        return float(stats.mannwhitneyu(groups[two_level[0]], groups[two_level[1]]).pvalue)
    return float(stats.kruskal(*groups.values()).pvalue)


def per_unit_gene_effects(df: pd.DataFrame, factor: str, levels: list[str], two_level, min_n: int) -> pd.DataFrame:
    rows = []
    for gene, g in df.groupby("feature"):
        groups = {lv: g.loc[g[factor] == lv, "pt"].to_numpy(float) for lv in levels}
        if any(len(v) < min_n for v in groups.values()):
            continue
        eff, lvl = level_effect(groups, two_level)
        rows.append((gene, eff, lvl, continuous_test(groups, two_level)))
    out = pd.DataFrame(rows, columns=["key", "effect", "level", "p"])
    out["q"] = bh(out["p"].tolist()) if len(out) else []
    return out


def replicated(a: pd.DataFrame, b: pd.DataFrame, thr: float, multi: bool) -> dict:
    m = a.merge(b, on="key", suffixes=("_1", "_2"))
    hit = ((m.effect_1.abs() >= thr) & (m.effect_2.abs() >= thr) & (m.q_1 < 0.05) & (m.q_2 < 0.05)
           & (np.sign(m.effect_1) == np.sign(m.effect_2)))
    if multi:
        hit &= m.level_1 == m.level_2
    n = len(m)
    return {"eligible": int(n), "affected": int(hit.sum()), "fraction": float(hit.sum() / n) if n else 0.0,
            "median_abs_effect": float(np.median(np.abs(m[["effect_1", "effect_2"]].to_numpy()))) if n else None,
            "table": m.assign(hit=hit)}


def single(a: pd.DataFrame, thr: float) -> float:
    if not len(a):
        return 0.0
    return float(((a.effect.abs() >= thr) & (a.q < 0.05)).sum() / len(a))


# ---------- E1 gene poly(A) ----------
WITHIN = {  # factor -> (column, levels, two-level order or None, kits)
    "barcode": ("barcode", ["barcode01", "barcode02", "barcode03", "barcode04"], None, ["DRB"]),
    "well": ("mx", ["1", "2", "3", "4"], None, ["DRB", "RNA"]),
    "time": ("time3", ["low", "high"], ("low", "high"), ["DRB", "RNA"]),
    "speed": ("speed3", ["low", "high"], ("low", "high"), ["DRB", "RNA"]),
}


def fc_df(reads, kit, rep, kind):
    d = reads[(reads.kit == kit) & (reads.rep == rep) & (reads.set == kind) & (reads.pt > 0)].copy()
    d["mx"] = d["mx"].astype(int).astype(str)
    return d


def e1(reads) -> dict:
    res = {}
    for name, (col, levels, two, kits) in WITHIN.items():
        res[name] = {}
        for kit in kits:
            effs = [per_unit_gene_effects(fc_df(reads, kit, r, "gene"), col, levels, two, MIN_GENE_READS) for r in (1, 2)]
            rep = replicated(*effs, EFFECT_NT, two is None)
            rep["pass"] = rep["fraction"] >= FRAC_PASS
            res[name][kit] = rep
    # kit: DRB r vs RNA r
    effs = []
    for r in (1, 2):
        d = pd.concat([fc_df(reads, "DRB", r, "gene"), fc_df(reads, "RNA", r, "gene")])
        effs.append(per_unit_gene_effects(d, "kit", ["DRB", "RNA"], ("DRB", "RNA"), MIN_GENE_READS))
    rep = replicated(*effs, EFFECT_NT, False)
    d = pd.concat([fc_df(reads, "RNA", 1, "gene"), fc_df(reads, "RNA", 2, "gene")])
    d["repl"] = d["rep"].astype(str)
    noise = single(per_unit_gene_effects(d, "repl", ["1", "2"], ("1", "2"), MIN_GENE_READS), EFFECT_NT)
    rep["noise_fraction"] = noise
    rep["pass"] = rep["fraction"] >= FRAC_PASS and rep["fraction"] >= 2 * noise
    res["kit"] = {"DRB_vs_RNA": rep}
    return res


# ---------- E2 site m6A ----------
def count_effects(tab: pd.DataFrame, levels: list[str], two_level) -> pd.DataFrame:
    """tab: key, level, n, k (reads, modified). Returns effect in percentage points."""
    rows = []
    for key, g in tab.groupby("key"):
        g = g.set_index("level")
        if any(lv not in g.index or g.loc[lv, "n"] < MIN_SITE_READS for lv in levels):
            continue
        n = {lv: float(g.loc[lv, "n"]) for lv in levels}
        k = {lv: float(g.loc[lv, "k"]) for lv in levels}
        if two_level:
            a, b = two_level
            eff, lvl = 100 * (k[b] / n[b] - k[a] / n[a]), b
            p = stats.fisher_exact([[k[a], n[a] - k[a]], [k[b], n[b] - k[b]]]).pvalue
        else:
            eff, lvl = 0.0, None
            for lv in levels:
                rk = sum(k[j] for j in levels if j != lv)
                rn = sum(n[j] for j in levels if j != lv)
                d = 100 * (k[lv] / n[lv] - rk / rn)
                if lvl is None or abs(d) > abs(eff):
                    eff, lvl = d, lv
            obs = np.array([[k[lv] for lv in levels], [n[lv] - k[lv] for lv in levels]])
            p = 1.0 if (obs.sum(axis=1) == 0).any() else stats.chi2_contingency(obs)[1]
        rows.append((key, eff, lvl, float(p)))
    out = pd.DataFrame(rows, columns=["key", "effect", "level", "p"])
    out["q"] = bh(out["p"].tolist()) if len(out) else []
    return out


def load_sites(sites_dir: str) -> dict[str, pd.DataFrame]:
    out = {}
    for f in glob.glob(f"{sites_dir}/*.sites.tsv"):
        unit = os.path.basename(f).split(".")[0]
        d = pd.read_csv(f, sep="\t")
        d["key"] = d.chrom + ":" + d.pos.astype(str) + ":" + d.strand
        out[unit] = d.rename(columns={"cov": "n", "nmod": "k"})[["key", "n", "k"]]
    return out


def e2(reads, m6a, sites) -> dict:
    res = {"barcode": {}}
    effs = []
    for r in (1, 2):
        parts = [sites[f"DRB{r}_bc{b}"].assign(level=f"barcode{b}") for b in ("01", "02", "03", "04")]
        effs.append(count_effects(pd.concat(parts), [f"barcode{b}" for b in ("01", "02", "03", "04")], None))
    rep = replicated(*effs, EFFECT_PP, True)
    rep["pass"] = rep["fraction"] >= FRAC_PASS
    res["barcode"]["DRB"] = rep
    effs = []
    for r in (1, 2):
        drb = pd.concat([sites[f"DRB{r}_bc{b}"] for b in ("01", "02", "03", "04")]).groupby("key", as_index=False)[["n", "k"]].sum()
        effs.append(count_effects(pd.concat([drb.assign(level="DRB"), sites[f"RNA{r}"].assign(level="RNA")]),
                                  ["DRB", "RNA"], ("DRB", "RNA")))
    rep = replicated(*effs, EFFECT_PP, False)
    noise = single(count_effects(pd.concat([sites["RNA1"].assign(level="1"), sites["RNA2"].assign(level="2")]),
                                 ["1", "2"], ("1", "2")), EFFECT_PP)
    rep["noise_fraction"] = noise
    rep["pass"] = rep["fraction"] >= FRAC_PASS and rep["fraction"] >= 2 * noise
    res["kit"] = {"DRB_vs_RNA": rep}
    # per-read factors
    j = m6a.merge(reads[reads.set == "gene"][["unit", "read_id", "kit", "rep", "mx", "time3", "speed3"]],
                  on=["unit", "read_id"])
    j["mx"] = j["mx"].astype(int).astype(str)
    for name in ("well", "time", "speed"):
        col, levels, two, kits = WITHIN[name]
        res[name] = {}
        for kit in kits:
            effs = []
            for r in (1, 2):
                d = j[(j.kit == kit) & (j.rep == r)]
                tab = d.groupby(["site", col]).called.agg(["count", "sum"]).reset_index()
                tab.columns = ["key", "level", "n", "k"]
                effs.append(count_effects(tab, levels, two))
            rep = replicated(*effs, EFFECT_PP, two is None)
            rep["pass"] = rep["fraction"] >= FRAC_PASS
            res[name][kit] = rep
    return res


# ---------- E3 SIRV ----------
def boot_effect(groups, two, lvl, n=1000):
    vals = []
    for _ in range(n):
        g = {k: RNG.choice(v, size=len(v), replace=True) for k, v in groups.items()}
        if two:
            vals.append(np.median(g[two[1]]) - np.median(g[two[0]]))
        else:
            rest = np.concatenate([g[j] for j in g if j != lvl])
            vals.append(np.median(g[lvl]) - np.median(rest))
    return [float(x) for x in np.quantile(vals, [0.025, 0.975])]


def sirv_effect(d, col, levels, two):
    groups = {lv: d.loc[d[col] == lv, "pt"].to_numpy(float) for lv in levels}
    groups = {k: v for k, v in groups.items() if len(v) >= MIN_SIRV}
    if len(groups) < 2 or (two and len(groups) < 2):
        return None
    eff, lvl = level_effect(groups, two if two and all(x in groups for x in two) else None)
    ci = boot_effect(groups, two, lvl)
    return {"effect": eff, "level": lvl, "ci": ci, "n": {k: len(v) for k, v in groups.items()},
            "medians": {k: float(np.median(v)) for k, v in groups.items()}}


def e3(reads) -> dict:
    res = {}
    for name, (col, levels, two, kits) in WITHIN.items():
        res[name] = {}
        for kit in kits:
            a, b = (sirv_effect(fc_df(reads, kit, r, "sirv"), col, levels, two) for r in (1, 2))
            ok = bool(a and b and abs(a["effect"]) >= EFFECT_NT and abs(b["effect"]) >= EFFECT_NT
                      and np.sign(a["effect"]) == np.sign(b["effect"]) and a["level"] == b["level"]
                      and (a["ci"][0] > 0 or a["ci"][1] < 0) and (b["ci"][0] > 0 or b["ci"][1] < 0))
            res[name][kit] = {"rep1": a, "rep2": b, "pass": ok}
    ks = []
    for r in (1, 2):
        d = pd.concat([fc_df(reads, "DRB", r, "sirv"), fc_df(reads, "RNA", r, "sirv")])
        ks.append(sirv_effect(d, "kit", ["DRB", "RNA"], ("DRB", "RNA")))
    r1 = fc_df(reads, "RNA", 1, "sirv").pt
    r2 = fc_df(reads, "RNA", 2, "sirv").pt
    noise = float(abs(np.median(r1) - np.median(r2))) if len(r1) and len(r2) else None
    a, b = ks
    ok = bool(a and b and noise is not None and abs(a["effect"]) >= EFFECT_NT and abs(b["effect"]) >= EFFECT_NT
              and np.sign(a["effect"]) == np.sign(b["effect"]) and (a["ci"][0] > 0 or a["ci"][1] < 0)
              and (b["ci"][0] > 0 or b["ci"][1] < 0) and min(abs(a["effect"]), abs(b["effect"])) >= 2 * noise)
    res["kit"] = {"DRB_vs_RNA": {"rep1": a, "rep2": b, "noise_abs_median_diff": noise, "pass": ok}}
    return res


# ---------- descriptive ----------
def describe(reads) -> dict:
    out = {}
    for unit, d in reads.groupby("unit"):
        s = d[(d.set == "sirv") & (d.pt > 0)].pt
        g = d[d.set == "gene"]
        out[unit] = {"gene_reads": len(g), "gene_reads_pt_gt0": int((g.pt > 0).sum()),
                     "sirv_reads": int((d.set == "sirv").sum()),
                     "sirv_pt_median": float(s.median()) if len(s) else None,
                     "sirv_pt_iqr": [float(x) for x in s.quantile([0.25, 0.75])] if len(s) else None,
                     "speed_median": float(g.speed.median()) if g.speed.notna().any() else None,
                     "end_reasons": g.er.value_counts(normalize=True).round(4).to_dict()}
    return out


def strip(o):
    if isinstance(o, dict):
        return {k: strip(v) for k, v in o.items() if k != "table"}
    return o


def main() -> None:
    reads_dir, sites_dir, out_dir = sys.argv[1:4]
    os.makedirs(out_dir, exist_ok=True)
    reads, m6a = load(reads_dir)
    reads = add_tertiles(reads)
    sites = load_sites(sites_dir)
    res = {"E1_gene_polyA": e1(reads), "E2_site_m6A": e2(reads, m6a, sites), "E3_SIRV_polyA": e3(reads),
           "descriptive": describe(reads)}
    passed = [f"{e}/{f}/{k}" for e in ("E1_gene_polyA", "E2_site_m6A", "E3_SIRV_polyA")
              for f, kits in res[e].items() for k, v in kits.items() if v.get("pass")]
    res["verdict"] = "PASS" if passed else "FAIL"
    res["passed"] = passed
    # keep per-key tables for figures
    for e in ("E1_gene_polyA", "E2_site_m6A"):
        for f, kits in res[e].items():
            for k, v in kits.items():
                if "table" in v:
                    v["table"].to_csv(f"{out_dir}/{e}.{f}.{k}.tsv", sep="\t", index=False)
    # binned poly(A) over time for animated figure
    rows = []
    for (kit, rep), d in reads[(reads.pt > 0)].groupby(["kit", "rep"]):
        for kind in ("gene", "sirv"):
            x = d[d.set == kind].dropna(subset=["t_hours"])
            if len(x) < 50:
                continue
            x = x.assign(tbin=(x.t_hours // 2) * 2)
            for tb, y in x.groupby("tbin"):
                if len(y) >= 50:
                    rows.append({"kit": kit, "rep": rep, "set": kind, "t_hours": float(tb), "n": len(y),
                                 "pt_median": float(y.pt.median())})
    pd.DataFrame(rows).to_csv(f"{out_dir}/polyA_by_time.tsv", sep="\t", index=False)
    with open(f"{out_dir}/results.json", "w") as fh:
        json.dump(strip(res), fh, indent=1, default=float)
    print(json.dumps({"verdict": res["verdict"], "passed": passed}, indent=1))


if __name__ == "__main__":
    main()
