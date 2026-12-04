#!/usr/bin/env python
# Original: 230e_se_tissue.py. Role: evaluate gi tissue se prediction.
"""Tissue level: how well does 450K methylation predict SE abundance, and how much of it
is cell composition? (SE version of 202_cpg_model.py + 09_compute_cell_composition_scores.py.)

For each target (SE abundance, or a Figure 7 module for comparison) and leaving one cohort
out, the same ridge as 202_/215c_ (2,000 in-fold features by |Spearman|) is fitted against:

  raw            the cohort-centred target as it is
  purity_resid   the target with InfiniumPurify regressed out within cohort
  comp_resid     the target with all 66 composition scores regressed out within cohort
  comp_resid_pc  the same with the 10 leading composition PCs (the Figure 7 setting)

and two baselines that read no target-selected CpG at all:

  purity_only    |Spearman| of purity with the target
  comp_only      leave-one-cohort-out ridge on the 66 composition scores alone

Figure 7 judged modules against the artefact family. SE abundance is a composition
quantity by construction, so the artefact family is the wrong yardstick here; the
composition-only model is the right one. If comp_only ~ raw, the CpG model is reading
composition and nothing more.

Usage: 17_evaluate_gi_tissue_se_prediction.py --levels L --beta B --tag T [--families f1,f2]
Writes ~/GWAS/out/MCP/se/tissue_<tag>.tsv
"""
import argparse
import os

import numpy as np
import pandas as pd
from scipy import stats
from scipy.stats import rankdata
from sklearn.linear_model import RidgeCV
from sklearn.preprocessing import StandardScaler

PUR = os.path.expanduser("~/KnowledgeBase/Firehose_Methylation/InfiniumPurify")
TC = os.path.expanduser("~/GWAS/out/MCP/tcga")
CM = os.path.expanduser("~/GWAS/out/MCP/comp")
SE = os.path.expanduser("~/GWAS/out/MCP/se")
COHORTS = ["COADREAD", "ESCA", "STAD", "PAAD"]
PURE = {"COADREAD": "COAD", "ESCA": "ESCA", "STAD": "STAD", "PAAD": "PAAD"}
NFEAT = 2000
NPC = 10
ALPHAS = np.logspace(0, 5, 12)

ap = argparse.ArgumentParser()
ap.add_argument("--levels", default=os.path.join(SE, "se_levels.tsv"))
ap.add_argument("--beta", default=os.path.join(SE, "beta_selected.tsv.gz"))
ap.add_argument("--tag", default="se")
ap.add_argument("--families", default="", help="keep only these target prefixes")
a = ap.parse_args()

lev = pd.read_csv(a.levels, sep="\t", index_col=0)
if a.families:
    keep = tuple(f + ":" for f in a.families.split(","))
    lev = lev[[c for c in lev.columns if c.startswith(keep)]]
es = pd.read_csv(os.path.join(TC, "expr_samples.tsv"), sep="\t").set_index("sample_id")
SB = pd.read_csv(a.beta, sep="\t", index_col=0)
C = pd.read_csv(os.path.join(CM, "composition_scores.tsv"), sep="\t", index_col=0)
cols = [c for c in SB.columns if c in lev.index and c in C.index
        and es.loc[c, "cohort"] in COHORTS]
SB, lev, C = SB[cols], lev.loc[cols], C.loc[cols]
coh = es["cohort"].reindex(cols)
print(f"{len(cols):,} tumours in {coh.nunique()} cohorts; {SB.shape[0]:,} CpGs; "
      f"{lev.shape[1]} targets; {C.shape[1]} composition scores", flush=True)

pur = {}
for g, p in PURE.items():
    t = pd.read_csv(os.path.join(PUR, f"{p}.txt"), sep="\t")
    for sn, v in zip(t["SampleName"], t["Purity_InfiniumPurify"]):
        pur["-".join(str(sn).split("-")[:3])] = pd.to_numeric(v, errors="coerce")
purity = pd.Series([pur.get(str(p), np.nan) for p in es.loc[cols, "PID"]], index=cols)

Z = SB.copy()
for g in COHORTS:
    k = (coh == g).values
    x = SB.loc[:, k]
    Z.loc[:, k] = x.sub(x.mean(axis=1), axis=0).div(x.std(axis=1).replace(0, np.nan), axis=0)
X = Z.fillna(0.0).T
RANKS = np.apply_along_axis(rankdata, 0, X.values)
Cv = C.values
Cc = Cv - Cv.mean(0)
u, sv, vt = np.linalg.svd(Cc, full_matrices=False)
Cpc = u[:, :NPC] * sv[:NPC]
print(f"{NPC} composition PCs carry {(sv[:NPC] ** 2).sum() / (sv ** 2).sum():.0%} "
      f"of the composition variance", flush=True)


def residualise(y, cov):
    out = pd.Series(np.nan, index=y.index)
    for g in COHORTS:
        k = (coh == g).values
        ok = k & y.notna().values & np.isfinite(cov).all(axis=1)
        if ok.sum() < 30:
            continue
        A = np.column_stack([np.ones(ok.sum()), cov[ok]])
        b, *_ = np.linalg.lstsq(A, y[ok].values, rcond=None)
        out[ok] = y[ok].values - A @ b
    return out


def lodo_cpg(y):
    pred = pd.Series(np.nan, index=y.index)
    for g in COHORTS:
        te = (coh == g).values
        tr = ~te & y.notna().values
        if tr.sum() < 100 or (te & y.notna().values).sum() < 20:
            continue
        ytr = y[tr]
        yr = rankdata(ytr.values)
        Xr = RANKS[tr]
        Xc, yc = Xr - Xr.mean(0), yr - yr.mean()
        den = np.sqrt((Xc ** 2).sum(0) * (yc ** 2).sum()) + 1e-12
        r = np.abs((Xc * yc[:, None]).sum(0) / den)
        sel = X.columns[np.argsort(-r)[:NFEAT]]
        sc = StandardScaler().fit(X.loc[tr, sel])
        m = RidgeCV(alphas=ALPHAS).fit(sc.transform(X.loc[tr, sel]), ytr)
        pred[te] = m.predict(sc.transform(X.loc[te, sel]))
    return pred


def lodo_comp(y):
    """Composition-only baseline: ridge on the 66 composition scores, no CpG selection."""
    pred = pd.Series(np.nan, index=y.index)
    for g in COHORTS:
        te = (coh == g).values
        tr = ~te & y.notna().values
        sc = StandardScaler().fit(Cv[tr])
        m = RidgeCV(alphas=np.logspace(-2, 4, 13)).fit(sc.transform(Cv[tr]), y[tr])
        pred[te] = m.predict(sc.transform(Cv[te]))
    return pred


def sp(x, y):
    m = x.notna() & y.notna()
    return float(stats.spearmanr(x[m], y[m]).statistic) if m.sum() > 25 else np.nan


rows = []
for t in lev.columns:
    y = lev[t].reindex(cols)
    y = y - y.groupby(coh).transform("mean")
    yp = residualise(y, purity.to_frame().values)
    yc = residualise(y, Cv)
    ypc = residualise(y, Cpc)
    ok = y.notna() & yc.notna()
    fam, name = t.split(":", 1)
    p_raw = lodo_cpg(y)
    rows.append({
        "family": fam, "target": name,
        "var_by_composition": 1 - np.var(yc[ok]) / np.var(y[ok]),
        "purity_only": abs(sp(purity, y)),
        "comp_only": sp(lodo_comp(y), y),
        "raw": sp(p_raw, y),
        "pred_vs_purity": abs(sp(p_raw, purity)),
        "purity_resid": sp(lodo_cpg(yp), yp),
        "comp_resid": sp(lodo_cpg(yc), yc),
        "comp_resid_pc": sp(lodo_cpg(ypc), ypc),
    })
    r = rows[-1]
    print(f"  {fam:10s} {name:5s} raw {r['raw']:.3f}  comp_only {r['comp_only']:.3f}  "
          f"purity_only {r['purity_only']:.3f}  comp_resid {r['comp_resid']:.3f}  "
          f"comp_resid_pc {r['comp_resid_pc']:.3f}  (composition explains "
          f"{r['var_by_composition']:.0%})", flush=True)

res = pd.DataFrame(rows)
out = os.path.join(SE, f"tissue_{a.tag}.tsv")
res.to_csv(out, sep="\t", index=False, float_format="%.4g")
pd.set_option("display.width", 220)
print("\n" + res.to_string(index=False, float_format=lambda v: f"{v:.3f}"))
print("\nfamily medians:")
print(res.groupby("family").median(numeric_only=True).round(3).to_string())
print("\nwrote", out)
