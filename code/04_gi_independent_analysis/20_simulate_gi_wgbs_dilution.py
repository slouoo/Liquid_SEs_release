#!/usr/bin/env python
# Original: 230h_se_wgbs_dilution.py. Role: simulate gi wgbs dilution.
"""Per-CpG (WGBS-like) dilution with SE targets (SE version of 226_wgbs_dilution.py).

Same optimistic simulation as 226_: TCGA tumours mixed per CpG into a synthetic healthy
cfDNA background built from the Loyfer sorted-cell atlas at published plasma proportions,
Dirichlet jitter per simulated donor, binomial redraw at a fixed per-CpG depth, LOCO ridge
with 2,000 in-fold features. Differences: the CpG space is the SE-selected one
(15_extract_tcga_gi_se_cpg_beta.R), the targets come from all_targets.tsv, and the folds run over the
four cohorts the SE table covers.

Writes ~/GWAS/out/MCP/se/<out>, rewritten after every pass.
"""
import argparse
import os

import numpy as np
import pandas as pd
from scipy import stats
from sklearn.linear_model import RidgeCV
from sklearn.preprocessing import StandardScaler

TC = os.path.expanduser("~/GWAS/out/MCP/tcga")
SE = os.path.expanduser("~/GWAS/out/MCP/se")
AT = os.path.expanduser("~/GWAS/data/MethAtlas")
COHORTS = ["COADREAD", "ESCA", "STAD", "PAAD"]
ALPHAS = np.logspace(0, 5, 12)

ap = argparse.ArgumentParser()
ap.add_argument("--levels", default=os.path.join(SE, "all_targets.tsv"))
ap.add_argument("--beta", default=os.path.join(SE, "beta_selected.tsv.gz"))
ap.add_argument("--families", default="se,se_cres")
ap.add_argument("--fractions", default="1.0,0.2,0.1,0.05,0.02")
ap.add_argument("--n-features", type=int, default=2000)
ap.add_argument("--depths", default="0,30,10")
ap.add_argument("--n-donors", type=int, default=100)
ap.add_argument("--background", default="cfdna")
ap.add_argument("--train", default="matched", help="matched, or both (adds pure)")
ap.add_argument("--out", default="wgbs_dilution.tsv")
a = ap.parse_args()
FR = [float(x) for x in a.fractions.split(",")]
DEPTHS = [int(x) for x in a.depths.split(",")]
rng = np.random.default_rng(23)

GROUPS = {
    "granulo":  ["Blood-Granulocytes"],
    "marrow":   ["Bone_marrow-Erythrocyte_progenitors"],
    "mono":     ["Blood-Monocytes", "Liver-Macrophages", "Lung-Interstitial-Macrophages"],
    "tcell":    ["Blood-T-"],
    "bcell":    ["Blood-B-"],
    "nk":       ["Blood-NK"],
    "endo":     ["Aorta-Endothel", "Lung-Alveolar-Endothel", "Liver-Endothelium",
                 "Kidney-Tubular-Endothel", "Saphenous-Vein-Endothel"],
    "hepato":   ["Liver-Hepatocytes"],
    "epi":      ["Colon-Left-Epithelial", "Colon-Right-Epithelial", "Lung-Alveolar-Epithelial",
                 "Gastric-body-Epithelial", "Pancreas-Acinar", "Esophagus-Epithelial"],
}
MIX = {
    "cfdna": {"granulo": .30, "marrow": .28, "mono": .09, "tcell": .09, "bcell": .03,
              "nk": .01, "endo": .09, "hepato": .05, "epi": .06},
    "leuko": {"granulo": .60, "mono": .15, "tcell": .17, "bcell": .05, "nk": .03},
}

lev = pd.read_csv(a.levels, sep="\t", index_col=0)
keep = tuple(f + ":" for f in a.families.split(","))
lev = lev[[c for c in lev.columns if c.startswith(keep)]]
es = pd.read_csv(os.path.join(TC, "expr_samples.tsv"), sep="\t").set_index("sample_id")
B = pd.read_csv(a.beta, sep="\t", index_col=0)
B = B.loc[:, B.columns.isin(lev.index)]
coh = es["cohort"].reindex(B.columns)
print(f"TCGA: {B.shape[0]:,} CpGs x {B.shape[1]} tumours; {lev.shape[1]} targets", flush=True)

A = pd.read_csv(os.path.join(AT, "atlas_beta.tsv.gz"), sep="\t", index_col=0)
cpg = B.index.intersection(A.index)
B, A = B.loc[cpg], A.loc[cpg]
print(f"{len(cpg):,} CpGs measured on both 450K and the WGBS atlas", flush=True)


def fill_rows(df):
    v = df.values.astype(np.float32)
    with np.errstate(invalid="ignore"):
        m = np.nanmean(v, axis=1)
    i = np.where(np.isnan(v))
    v[i] = np.take(m, i[0])
    return pd.DataFrame(v, index=df.index, columns=df.columns)


B, A = fill_rows(B), fill_rows(A)
ok = np.isfinite(B.values).all(1) & np.isfinite(A.values).all(1)
B, A = B[ok], A[ok]
print(f"{ok.sum():,} CpGs retained after dropping rows with no coverage", flush=True)

Y = lev.reindex(B.columns)
Y = Y - Y.groupby(coh.values).transform("mean")


def synth_donors(recipe, n):
    p = MIX[recipe]
    cols = {g: [c for c in A.columns if any(c.startswith(k) for k in GROUPS[g])] for g in p}
    for g, c in cols.items():
        if not c:
            raise SystemExit(f"no atlas column for group {g}")
    w = np.array(list(p.values()))
    out = np.zeros((A.shape[0], n), dtype=np.float32)
    for j in range(n):
        frac = rng.dirichlet(w * 50)
        for g, f in zip(p, frac):
            out[:, j] += f * A[rng.choice(cols[g])].values
    return out


def mixture(Bt, Hsel, f, depth):
    x = f * Bt + (1 - f) * Hsel
    if depth > 0 and f < 1.0:
        x = rng.binomial(depth, np.clip(x, 0, 1)) / depth
    z = (x - x.mean(1, keepdims=True)) / (x.std(1, keepdims=True) + 1e-9)
    return z.astype(np.float32)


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
            ytr = Y[t].values[tr]
            yc = ytr - ytr.mean()
            den = np.sqrt(ss * (yc ** 2).sum()) + 1e-12
            r = np.abs((Xc.T @ yc) / den)
            sel = np.argsort(-r)[:a.n_features]
            sc = StandardScaler().fit(Xtr[:, sel])
            m = RidgeCV(alphas=ALPHAS).fit(sc.transform(Xtr[:, sel]), ytr)
            P.loc[te, t] = m.predict(sc.transform(Xte[:, sel]))
    return P


Bt = B.values
out = os.path.join(SE, a.out)
rows = []
for recipe in a.background.split(","):
    H = synth_donors(recipe, a.n_donors)
    Hsel = H[:, rng.integers(0, a.n_donors, size=Bt.shape[1])]
    print(f"\n### background {recipe}: {a.n_donors} simulated healthy plasma methylomes",
          flush=True)
    for depth in DEPTHS:
        Zpure = mixture(Bt, Hsel, 1.0, depth)
        for f in FR:
            Zmix = Zpure if f == 1.0 else mixture(Bt, Hsel, f, depth)
            modes = [("pure", Zpure)] if f == 1.0 else \
                ([("matched", Zmix)] if a.train == "matched" else
                 [("pure", Zpure), ("matched", Zmix)])
            for how, Ztr in modes:
                P = lodo_all(Ztr, Zmix)
                for t in Y.columns:
                    fam, name = t.split(":", 1)
                    rows.append({"background": recipe, "depth": depth, "fraction": f,
                                 "train": how, "family": fam, "target": name,
                                 "rho": float(stats.spearmanr(P[t], Y[t]).statistic)})
            pd.DataFrame(rows).to_csv(out, sep="\t", index=False, float_format="%.4g")
            print(f"  depth {depth or 'exact'}, fraction {f} done", flush=True)

res = pd.DataFrame(rows)
pd.set_option("display.width", 240)
for recipe in res["background"].unique():
    for depth in DEPTHS:
        x = res[(res["background"] == recipe) & (res["depth"] == depth)]
        piv = x.pivot_table(index=["family", "target"], columns="fraction", values="rho")
        print(f"\n=== {recipe} background, depth {depth or 'exact'} ===")
        print(piv.round(3).to_string())
        print("family medians:")
        print(piv.groupby(level=0).median().round(3).to_string())
