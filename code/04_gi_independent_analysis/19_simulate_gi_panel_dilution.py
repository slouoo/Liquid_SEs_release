#!/usr/bin/env python
# Original: 230g_se_panel_dilution.py. Role: simulate gi panel dilution.
"""Panel dilution with SE targets (SE version of 203c_dilution.py).

Identical to 203c_ - TCGA tumours mixed into the 46 real healthy plasma samples of
GSE149438 in the gitBS panel region space, binomial redraw at the healthy samples' own
coverage, leave-one-cohort-out ridge with 2,000 in-fold features, pure and matched training -
except that the targets come from all_targets.tsv (18_build_gi_residual_targets.py) and the folds run over
the four cohorts the SE table covers.

Writes ~/GWAS/out/MCP/se/panel_dilution.tsv
"""
import argparse
import os

import numpy as np
import pandas as pd
from scipy import stats
from sklearn.linear_model import RidgeCV
from sklearn.preprocessing import StandardScaler

GI = os.path.expanduser("~/Mscore/GI")
TC = os.path.expanduser("~/GWAS/out/MCP/tcga")
SE = os.path.expanduser("~/GWAS/out/MCP/se")
COHORTS = ["COADREAD", "ESCA", "STAD", "PAAD"]

ap = argparse.ArgumentParser()
ap.add_argument("--levels", default=os.path.join(SE, "all_targets.tsv"))
ap.add_argument("--out", default=os.path.join(SE, "panel_dilution.tsv"))
ap.add_argument("--fractions", default="1.0,0.5,0.2,0.1,0.05,0.02")
ap.add_argument("--n-features", type=int, default=2000)
ap.add_argument("--noise", action="store_true", default=True)
ap.add_argument("--no-noise", dest="noise", action="store_false")
ap.add_argument("--min-tbase", type=int, default=20)
a = ap.parse_args()
FR = [float(x) for x in a.fractions.split(",")]
rng = np.random.default_rng(23)

sheet = pd.read_csv(os.path.join(GI, "GSE149438_samplesheet.txt"), sep="\t")
sheet = sheet[sheet["SRX"].astype(str).str.startswith("SRX")]
healthy = sheet.loc[sheet["Class"] == "Normal", "SRX"].tolist()
mm, tb = {}, {}
for s in healthy:
    f = os.path.join(GI, "stat", f"{s}.tsv")
    if not os.path.exists(f):
        continue
    t = pd.read_csv(f, sep="\t", usecols=["chr", "start", "end", "tBase", "MM"],
                    na_values=["NaN"])
    mm[s] = t["MM"].values
    tb[s] = t["tBase"].values
H = pd.DataFrame(mm)
T = pd.DataFrame(tb)
H.index = T.index = np.arange(len(H))
print(f"healthy plasma: {H.shape[1]} samples x {H.shape[0]:,} regions", flush=True)

B = pd.read_csv(os.path.join(TC, "tcga_region_beta.tsv.gz"), sep="\t", index_col=0)
lev = pd.read_csv(a.levels, sep="\t", index_col=0)
es = pd.read_csv(os.path.join(TC, "expr_samples.tsv"), sep="\t").set_index("sample_id")
B = B.loc[:, B.columns.isin(lev.index)]
coh = es["cohort"].reindex(B.columns)
B = B.loc[:, coh.isin(COHORTS).values]
coh = coh[B.columns]
print(f"TCGA: {B.shape[1]} tumours in {coh.nunique()} cohorts, {lev.shape[1]} targets",
      flush=True)

reg = B.index.intersection(H.index)
usable = ((T.loc[reg] >= a.min_tbase).mean(axis=1) > 0.8) & \
         (H.loc[reg].notna().mean(axis=1) > 0.8) & (B.loc[reg].notna().mean(axis=1) > 0.9)
reg = reg[usable.values]
print(f"{len(reg):,} regions measured in both, at >= {a.min_tbase} covered bases",
      flush=True)
Bt = B.loc[reg].astype(np.float32)
Hh = H.loc[reg].astype(np.float32)
Tt = T.loc[reg].astype(np.float32)


def fill_rows(df):
    v = df.values.astype(np.float32)
    m = np.nanmean(v, axis=1)
    i = np.where(np.isnan(v))
    v[i] = np.take(m, i[0])
    return pd.DataFrame(v, index=df.index, columns=df.columns)


Bt, Hh = fill_rows(Bt), fill_rows(Hh)
partner = rng.integers(0, Hh.shape[1], size=Bt.shape[1])
Hsel = Hh.values[:, partner]
depth = np.median(Tt.values, axis=1)[:, None]


def mixture(f):
    x = f * Bt.values + (1 - f) * Hsel
    if a.noise and f < 1.0:
        n = np.clip(np.round(np.broadcast_to(depth, x.shape)), 5, 2000).astype(np.int64)
        x = rng.binomial(n, np.clip(x, 0, 1)) / n
    z = (x - x.mean(1, keepdims=True)) / (x.std(1, keepdims=True) + 1e-9)
    return z.astype(np.float32)


Y = lev.reindex(B.columns)
Y = Y - Y.groupby(coh.values).transform("mean")


def lodo_all(Ztr_all, Zte_all):
    P = pd.DataFrame(np.nan, index=B.columns, columns=Y.columns)
    for g in COHORTS:
        te = (coh == g).values
        tr = ~te
        Xtr = np.ascontiguousarray(Ztr_all[:, tr].T)
        Xte = np.ascontiguousarray(Zte_all[:, te].T)
        Xc = Xtr - Xtr.mean(0)
        ss = (Xc ** 2).sum(0)
        for t in Y.columns:
            ok = np.isfinite(Y[t].values[tr])
            ytr = Y[t].values[tr][ok]
            yc = ytr - ytr.mean()
            den = np.sqrt(((Xc[ok] - Xc[ok].mean(0)) ** 2).sum(0) * (yc ** 2).sum()) + 1e-12
            r = np.abs((Xc[ok].T @ yc) / den)
            sel = np.argsort(-r)[:a.n_features]
            sc = StandardScaler().fit(Xtr[ok][:, sel])
            m = RidgeCV(alphas=np.logspace(0, 5, 12)).fit(sc.transform(Xtr[ok][:, sel]), ytr)
            P.loc[te, t] = m.predict(sc.transform(Xte[:, sel]))
    return P


Zpure = mixture(1.0)
rows = []
for f in FR:
    Zmix = Zpure if f == 1.0 else mixture(f)
    for how, Ztr in (("pure", Zpure), ("matched", Zmix)):
        if f == 1.0 and how == "matched":
            continue
        P = lodo_all(Ztr, Zmix)
        for t in Y.columns:
            fam, name = t.split(":", 1)
            m = P[t].notna() & Y[t].notna()
            rows.append({"fraction": f, "train": how, "family": fam, "target": name,
                         "rho": float(stats.spearmanr(P[t][m], Y[t][m]).statistic)})
    pd.DataFrame(rows).to_csv(a.out, sep="\t", index=False, float_format="%.4g")
    print(f"fraction {f} done", flush=True)

res = pd.DataFrame(rows)
pd.set_option("display.width", 220)
for how in ("pure", "matched"):
    x = res[(res["train"] == how) | (res["fraction"] == 1.0)]
    piv = x.pivot_table(index=["family", "target"], columns="fraction", values="rho")
    print(f"\n=== trained on {how}: rho against ctDNA fraction ===")
    print(piv.round(3).to_string())
    print("family medians:")
    print(piv.groupby(level=0).median().round(3).to_string())
