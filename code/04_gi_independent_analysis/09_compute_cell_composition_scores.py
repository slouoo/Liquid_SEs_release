#!/usr/bin/env python
"""Calculate composition scores from methylation at cell-type marker probes.

For each sample, score each cell type by the negative mean methylation of its
hypomethylated marker probes. Include GSE167998 leukocyte subsets when available.
Compare leave-one-cohort-out predictions before and after adjusting the targets
for InfiniumPurify or cell composition.

Writes composition_scores.tsv and composition_test[TAG].tsv in GI_COMPOSITION_DIR.
"""
import os

import numpy as np
import pandas as pd
from scipy import stats
from scipy.stats import rankdata
from sklearn.linear_model import RidgeCV
from sklearn.preprocessing import StandardScaler

KB = os.environ.get("INFINIUM_PURITY_DIR", os.path.join(
    os.environ.get("TCGA_FIREHOSE_DIR", "data/Firehose"), "Firehose_Methylation", "InfiniumPurify"))
TC = os.environ.get("GI_TCGA_DIR", "results/gi/tcga")
CM = os.environ.get("GI_COMPOSITION_DIR", "results/gi/comp")
COHORTS = ["COADREAD", "ESCA", "STAD", "LIHC", "PAAD"]
PURITY_CANCERS = ("COAD", "READ", "ESCA", "STAD", "LIHC", "PAAD")
MIN_PROBES = 30
NFEAT = 2000

lev = pd.read_csv(os.path.join(TC, "module_levels.tsv"), sep="\t", index_col=0)
es = pd.read_csv(os.path.join(TC, "expr_samples.tsv"), sep="\t").set_index("sample_id")
MB = pd.read_csv(os.path.join(CM, "tcga_marker_beta.tsv.gz"), sep="\t", index_col=0)
SB = pd.read_csv(os.path.join(TC, "beta_selected.tsv.gz"), sep="\t", index_col=0)
mp = pd.read_csv(os.path.join(CM, "marker_probes.tsv"), sep="\t")
cols = [c for c in MB.columns if c in SB.columns and c in lev.index]
MB, SB, lev = MB[cols], SB[cols], lev.loc[cols]
coh = es["cohort"].reindex(cols)
print(f"{len(cols):,} tumours; {MB.shape[0]:,} marker probes, "
      f"{SB.shape[0]:,} module probes, overlap "
      f"{len(MB.index.intersection(SB.index)):,}", flush=True)

pur = {}
for p in PURITY_CANCERS:
    f = os.path.join(KB, f"{p}.txt")
    if not os.path.exists(f):
        continue
    t = pd.read_csv(f, sep="\t")
    for sn, v in zip(t["SampleName"], t["Purity_InfiniumPurify"]):
        pur["-".join(str(sn).split("-")[:3])] = pd.to_numeric(v, errors="coerce")
purity = pd.Series([pur.get(str(p), np.nan) for p in es.loc[cols, "PID"]], index=cols)

# --- composition scores ----------------------------------------------------------
hypo = mp[mp["direction"] == "hypo"]
scores = {}
# the subsets CellMethMarker does not resolve, called one-versus-rest from GSE167998
SUB = os.environ.get("SUBSETS", "1") == "1"
if SUB and os.path.exists(os.path.join(CM, "tcga_subset_beta.tsv.gz")):
    SBb = pd.read_csv(os.path.join(CM, "tcga_subset_beta.tsv.gz"), sep="\t",
                      index_col=0)[cols]
    sub = pd.read_csv(os.path.join(CM, "subset_markers.tsv"), sep="\t")
    for ct, g in sub.groupby("cell_type"):
        pr = SBb.index.intersection(g["probe"].unique())
        if len(pr) >= 25:
            scores["subset:" + ct] = -SBb.loc[pr].mean()
    print(f"{len(scores)} leukocyte-subset scores added", flush=True)
for ct, g in hypo.groupby("cell_type"):
    pr = MB.index.intersection(g["probe"].unique())
    if len(pr) < MIN_PROBES:
        continue
    s = -MB.loc[pr].mean()                    # hypo markers: less methylation = more cells
    scores[ct] = s
C = pd.DataFrame(scores)
C = C.sub(C.groupby(coh.values).transform("mean")).div(
    C.groupby(coh.values).transform("std").replace(0, np.nan)).fillna(0.0)
C.to_csv(os.path.join(CM, "composition_scores.tsv"), sep="\t", float_format="%.4f")
print(f"{C.shape[1]} cell types with >= {MIN_PROBES} marker probes", flush=True)
q = pd.Series({ct: stats.spearmanr(C[ct], purity, nan_policy="omit").statistic
               for ct in C.columns}).sort_values()
print("\ncomposition score against tumour purity (sanity check):")
print(pd.concat([q.head(8), q.tail(8)]).to_string(float_format=lambda v: f"{v:.3f}"))

Z = SB.copy()
for g in COHORTS:
    k = (coh == g).values
    x = SB.loc[:, k]
    Z.loc[:, k] = x.sub(x.mean(axis=1), axis=0).div(x.std(axis=1).replace(0, np.nan),
                                                    axis=0)
X = Z.fillna(0.0).T
RANKS = np.apply_along_axis(rankdata, 0, X.values)


def residualise(y, cov):
    """Remove cov (one or many columns) from y by least squares, within cohort."""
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


def lodo(y):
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
        m = RidgeCV(alphas=np.logspace(0, 5, 12)).fit(sc.transform(X.loc[tr, sel]), ytr)
        pred[te] = m.predict(sc.transform(X.loc[te, sel]))
    return pred


def sp(a, b):
    m = a.notna() & b.notna()
    return float(stats.spearmanr(a[m], b[m]).statistic) if m.sum() > 25 else np.nan


# Fifty-four covariates against 178 tumours in the smallest cohort removes real signal
# along with composition. The sensitivity run uses the leading principal components
# instead, which spend a tenth of the degrees of freedom on the same structure.
NPC = int(os.environ.get("NPC", "0"))
if NPC:
    Cc = C.values - C.values.mean(0)
    u, sv, vt = np.linalg.svd(Cc, full_matrices=False)
    Cv = (u[:, :NPC] * sv[:NPC])
    print(f"using {NPC} composition PCs, "
          f"{(sv[:NPC] ** 2).sum() / (sv ** 2).sum():.0%} of the variance", flush=True)
else:
    Cv = C.values
Pv = purity.to_frame().values
rows = []
for cm in lev.columns:
    y = lev[cm].reindex(cols)
    y = y - y.groupby(coh).transform("mean")
    yp = residualise(y, Pv)
    yc = residualise(y, Cv)
    # how much of the level is composition at all
    r2 = np.nan
    ok = y.notna() & yc.notna()
    if ok.sum() > 50:
        r2 = 1 - np.var(yc[ok]) / np.var(y[ok])
    fam, name = cm.split(":", 1)
    rows.append({"family": fam, "cm": name,
                 "var_explained_by_composition": r2,
                 "rho_raw": sp(lodo(y), y),
                 "rho_purity_resid": sp(lodo(yp), yp),
                 "rho_composition_resid": sp(lodo(yc), yc)})
    print(f"  {fam:11s} {name}  raw {rows[-1]['rho_raw']:.3f}  "
          f"purity {rows[-1]['rho_purity_resid']:.3f}  "
          f"composition {rows[-1]['rho_composition_resid']:.3f}  "
          f"(composition explains {r2:.0%})", flush=True)

res = pd.DataFrame(rows)
res.to_csv(os.path.join(CM, f"composition_test{os.environ.get('TAG', '')}.tsv"), sep="\t", index=False,
           float_format="%.4g")
pd.set_option("display.width", 200)
print("\n=== module level predicted from methylation, after removing composition ===")
print(res.sort_values(["family", "rho_composition_resid"], ascending=[True, False])
      .to_string(index=False, float_format=lambda v: f"{v:.3f}"))
for fam in ("biological", "artefact"):
    x = res[res["family"] == fam]
    print(f"\n{fam}: median raw {x['rho_raw'].median():.3f}, "
          f"purity-residual {x['rho_purity_resid'].median():.3f}, "
          f"composition-residual {x['rho_composition_resid'].median():.3f}; "
          f"composition explains a median {x['var_explained_by_composition'].median():.0%}")
