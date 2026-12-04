#!/usr/bin/env python
# Original: 04_build_inputs.py. Role: build simulation inputs AC.
"""Build the Liquid EcoTyper input files for analyses A and C from public data only.

All inputs are at the 38,431 model CpGs, GRCh38 chrom/start/end + one beta column per
sample, no missing values (the website's format). Components:

  blood cell types   GSE186458 sorted WGBS (granulocytes, monocytes, T, B, NK,
                     erythroid progenitors), plus endothelium and hepatocytes
  healthy cfDNA      GSE186458 CNVS-NORM cfDNA WGBS, 23 donors (real plasma)
  tumour             TCGA SKCM 450K, the cohort Liquid EcoTyper was trained on

A1  synthetic healthy plasma, NO tumour DNA. Lymphocyte share of the leukocyte part
    r = lymph / (gran + mono + lymph) on a grid from 0.05 to 0.50 (NLR 19 to 1), other
    components at published cfDNA proportions; 6 random donor draws per grid point.
A2  real healthy cfDNA, NO tumour DNA, with a spike of lymphocyte or granulocyte DNA:
    (1 - s) * cfDNA + s * component, s in {0, 0.05, 0.10, 0.20, 0.30}.
C   dilution: 40 SKCM tumours spanning the range of SE7 (Supplementary Table 13) mixed
    into a real healthy cfDNA donor at f in {1, 0.4, 0.2, 0.1, 0.05, 0.02, 0.01, 0};
    at f = 0.02 and 0.05 also on a background spiked with 20% lymphocyte or granulocyte DNA.

Missing values are filled per CpG with the mean of the same component (tumours: all SKCM
tumours; a cell type: its other donors; cfDNA: all cfDNA donors), then with the mean over
all atlas samples. Design tables record every sample's true composition.

Writes ~/Liquid_SEs/results/04_inputs/{LSE_A.tsv, LSE_C.tsv, design_A.tsv, design_C.tsv}
"""
import os

import numpy as np
import pandas as pd

ROOT = os.path.expanduser("~/Liquid_SEs")
R = os.path.join(ROOT, "results")
OUT = os.path.join(R, "04_inputs")
os.makedirs(OUT, exist_ok=True)
rng = np.random.default_rng(20261202)

feat = pd.read_csv(os.path.join(R, "02_model_features", "model_cpgs.tsv"), sep="\t")
probes = feat["probe"].values
A = pd.read_csv(os.path.join(R, "03_atlas_model", "atlas_beta.tsv.gz"), sep="\t", index_col=0)
S = pd.read_csv(os.path.join(R, "03_atlas_model", "samples.tsv"), sep="\t")
T = pd.read_csv(os.path.join(R, "03_tcga_skcm", "skcm_model_beta.tsv.gz"), sep="\t", index_col=0)
TS = pd.read_csv(os.path.join(R, "03_tcga_skcm", "skcm_samples.tsv"), sep="\t")
A, T = A.loc[probes], T.loc[probes]

GROUPS = {
    "gran": ["Blood-Granulocytes"], "mono": ["Blood-Monocytes"],
    "T": ["Blood-T-CD4", "Blood-T-CD8", "Blood-T-CD3"], "B": ["Blood-B"], "NK": ["Blood-NK"],
    "ery": ["Bone_marrow-Erythrocyte_progenitors"],
    "endo": ["Aorta-Endothel", "Saphenous-Vein-Endothel", "Lung-Alveolar-Endothel",
             "Kidney-Glomerular-Endothel", "Kidney-Tubular-Endothel", "Liver-Endothelium",
             "Pancreas-Endothel"],
    "hep": ["Liver-Hepatocytes"], "cfDNA": ["cfDNA"],
}
members = {g: S.loc[S["group"].isin(v), "sample"].tolist() for g, v in GROUPS.items()}
missing = [g for g, m in members.items() if not m]
if missing:
    raise SystemExit(f"atlas groups not downloaded yet: {missing}")
print({g: len(m) for g, m in members.items()}, flush=True)

# Fill missing values within component, then with the global atlas mean. 48 model CpGs
# are uncovered in every atlas sample (mostly chr6 HLA and chrX); those take the SKCM
# tumour mean. That value is identical in every sample built here, so it adds no
# between-sample variation.
glob = A.mean(axis=1).fillna(T.mean(axis=1))
for g, m in members.items():
    sub = A[m]
    A[m] = sub.apply(lambda c: c.fillna(sub.mean(axis=1))).apply(lambda c: c.fillna(glob))
T = T.apply(lambda c: c.fillna(T.mean(axis=1))).apply(lambda c: c.fillna(glob))
assert not A[sum(members.values(), [])].isna().any().any() and not T.isna().any().any()


def donor(g):
    return A[rng.choice(members[g])].values


def lymph_mix():
    return 0.7 * donor("T") + 0.2 * donor("B") + 0.1 * donor("NK")


cols, design = {}, []

# ---- A1: synthetic, no tumour -----------------------------------------------------
BASE = {"gran": .30, "mono": .09, "lymph": .13, "ery": .28, "endo": .09, "hep": .05}
leuko = BASE["gran"] + BASE["mono"] + BASE["lymph"]
gm = BASE["gran"] / (BASE["gran"] + BASE["mono"])
for r in (0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.40, 0.50):
    p = dict(BASE, lymph=leuko * r, gran=leuko * (1 - r) * gm, mono=leuko * (1 - r) * (1 - gm))
    tot = sum(p.values())
    p = {k: v / tot for k, v in p.items()}
    for rep in range(1, 7):
        x = (p["gran"] * donor("gran") + p["mono"] * donor("mono") + p["lymph"] * lymph_mix()
             + p["ery"] * donor("ery") + p["endo"] * donor("endo") + p["hep"] * donor("hep"))
        name = f"A1_r{r:.2f}_rep{rep}"
        cols[name] = x
        design.append({"sample": name, "set": "A1", "tumour_frac": 0.0, "lymph_share": r,
                       **{f"p_{k}": round(v, 4) for k, v in p.items()}})

# ---- A2: real healthy cfDNA, no tumour, spiked ------------------------------------
for d in members["cfDNA"]:
    base = A[d].values
    short = d.replace("CNVS-NORM-", "").split("-cfDNA")[0]
    for comp in ("none", "lymph", "gran"):
        for s in ((0.0,) if comp == "none" else (0.05, 0.10, 0.20, 0.30)):
            add = lymph_mix() if comp == "lymph" else donor("gran") if comp == "gran" else 0
            x = (1 - s) * base + s * add if s else base
            name = f"A2_{short}_{comp}{s:.2f}"
            cols[name] = x
            design.append({"sample": name, "set": "A2", "tumour_frac": 0.0, "donor": d,
                           "spike": comp, "spike_frac": s})
A_cols = list(cols)

# ---- C: dilution of SKCM tumours into real healthy cfDNA --------------------------
TS = TS[TS["barcode"].isin(T.columns)].sort_values("SE7").reset_index(drop=True)
pick = TS.iloc[np.linspace(0, len(TS) - 1, 40).round().astype(int)]
for _, t in pick.iterrows():
    tum = T[t["barcode"]].values
    d = rng.choice(members["cfDNA"])
    base = A[d].values
    lym, gra = lymph_mix(), donor("gran")
    plans = [(f, "base", base) for f in (1.0, 0.4, 0.2, 0.1, 0.05, 0.02, 0.01, 0.0)]
    plans += [(f, k, 0.8 * base + 0.2 * v) for f in (0.05, 0.02) for k, v in
              (("lymph20", lym), ("gran20", gra))]
    for f, bg, b in plans:
        name = f"C_{t['barcode']}_f{f:.2f}_{bg}"
        cols[name] = f * tum + (1 - f) * b
        design.append({"sample": name, "set": "C", "tumour": t["barcode"], "tumour_frac": f,
                       "background": bg, "donor": d, "purity": t["purity"],
                       **{f"SE{i}": t[f"SE{i}"] for i in range(1, 10)}})
C_cols = [c for c in cols if c.startswith("C_")]

coord = feat[["chr_hg38", "start_hg38", "end_hg38"]].set_axis(["chrom", "start", "end"], axis=1)
for tag, cc in (("A", A_cols), ("C", C_cols)):
    M = pd.DataFrame({c: np.clip(cols[c], 0, 1) for c in cc}).round(4)
    assert not M.isna().any().any() and M.columns.is_unique
    out = pd.concat([coord.reset_index(drop=True), M], axis=1)
    f = os.path.join(OUT, f"LSE_{tag}.tsv")
    out.to_csv(f, sep="\t", index=False)
    print(f"{f}: {M.shape[1]} samples, {os.path.getsize(f) / 1e6:.0f} MB", flush=True)
D = pd.DataFrame(design)
D[D["set"] != "C"].to_csv(os.path.join(OUT, "design_A.tsv"), sep="\t", index=False)
D[D["set"] == "C"].to_csv(os.path.join(OUT, "design_C.tsv"), sep="\t", index=False)
print("design tables written")
