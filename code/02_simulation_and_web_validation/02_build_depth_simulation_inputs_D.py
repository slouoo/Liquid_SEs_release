#!/usr/bin/env python
# Original: 06_build_depth_inputs.py. Role: build depth simulation inputs D.
"""A dilution set that adds the two things the first one left out: sequencing depth, and
more than one healthy donor per tumour.

The mixtures of `01_build_simulation_inputs_AC.py` are noise-free linear combinations of beta values, so
the tracking they show is an upper bound; and each tumour was paired with a single random
donor, which left a nuisance correlation of up to |rho| = 0.27 at zero tumour DNA. Here:

  depth      every beta is redrawn as Binomial(d, beta)/d per CpG, at d = 10 and d = 30.
             The paper reports a minimum median CpG depth of 10x for its plasma samples.
             The atlas cfDNA profiles have a median of 83x, so resampling at 10x makes the
             10x term dominant rather than double counting it.
  donors     each tumour is mixed into three different healthy donors, so the donor
             assignment can be averaged over instead of confounding the estimate.
  baselines  all 23 donors are included at every depth with no tumour DNA, so each
             (tumour, donor, depth) combination has its own tumour-free baseline.

The same 40 tumours as set C, in the same order, so the two are comparable. Fractions are
restricted to 5% and 2%, which bracket the published cohort's median ctDNA of 1.86%.

Writes ~/Liquid_SEs/results/06_depth_inputs/{LSE_D.tsv, design_D.tsv}
"""
import os

import numpy as np
import pandas as pd

ROOT = os.path.expanduser("~/Liquid_SEs")
R = os.path.join(ROOT, "results")
OUT = os.path.join(R, "06_depth_inputs")
os.makedirs(OUT, exist_ok=True)
rng = np.random.default_rng(6)
DEPTHS = [0, 30, 10]          # 0 means no resampling
FR = [0.05, 0.02]
N_DONORS = 3

feat = pd.read_csv(os.path.join(R, "02_model_features", "model_cpgs.tsv"), sep="\t")
probes = feat["probe"].values
A = pd.read_csv(os.path.join(R, "03_atlas_model", "atlas_beta.tsv.gz"), sep="\t", index_col=0)
S = pd.read_csv(os.path.join(R, "03_atlas_model", "samples.tsv"), sep="\t")
T = pd.read_csv(os.path.join(R, "03_tcga_skcm", "skcm_model_beta.tsv.gz"), sep="\t", index_col=0)
A, T = A.loc[probes], T.loc[probes]
cf = S.loc[S["group"] == "cfDNA", "sample"].tolist()

glob = A.mean(axis=1).fillna(T.mean(axis=1))
A[cf] = A[cf].apply(lambda c: c.fillna(A[cf].mean(axis=1))).apply(lambda c: c.fillna(glob))
T = T.apply(lambda c: c.fillna(T.mean(axis=1))).apply(lambda c: c.fillna(glob))
assert not A[cf].isna().any().any() and not T.isna().any().any()
print(f"{len(cf)} healthy donors, {T.shape[1]} tumours, {len(probes):,} CpGs", flush=True)

# the same 40 tumours as set C
dC = pd.read_csv(os.path.join(R, "04_inputs", "design_C.tsv"), sep="\t")
tumours = list(dict.fromkeys(dC["tumour"]))
assert len(tumours) == 40 and all(t in T.columns for t in tumours)


def sample_at(x, depth):
    if depth == 0:
        return x
    return rng.binomial(depth, np.clip(x, 0, 1)) / depth


cols, design = {}, []
for d in DEPTHS:
    for donor in cf:
        name = f"D_base_{donor.replace('CNVS-NORM-', '').split('-cfDNA')[0]}_d{d}"
        cols[name] = sample_at(A[donor].values, d)
        design.append({"sample": name, "set": "baseline", "tumour": "", "donor": donor,
                       "tumour_frac": 0.0, "depth": d})
for t in tumours:
    tum = T[t].values
    donors = rng.choice(cf, size=N_DONORS, replace=False)
    for donor in donors:
        short = donor.replace("CNVS-NORM-", "").split("-cfDNA")[0]
        for f in FR:
            mix = f * tum + (1 - f) * A[donor].values
            for d in DEPTHS:
                name = f"D_{t}_{short}_f{f:.2f}_d{d}"
                cols[name] = sample_at(mix, d)
                design.append({"sample": name, "set": "mix", "tumour": t, "donor": donor,
                               "tumour_frac": f, "depth": d})

coord = feat[["chr_hg38", "start_hg38", "end_hg38"]].set_axis(["chrom", "start", "end"], axis=1)
M = pd.DataFrame({c: np.clip(v, 0, 1) for c, v in cols.items()}).round(4)
assert not M.isna().any().any() and M.columns.is_unique
out = pd.concat([coord.reset_index(drop=True), M], axis=1)
f_out = os.path.join(OUT, "LSE_D.tsv")
out.to_csv(f_out, sep="\t", index=False)
pd.DataFrame(design).to_csv(os.path.join(OUT, "design_D.tsv"), sep="\t", index=False)
print(f"{M.shape[1]} samples ({len(cf) * len(DEPTHS)} baselines + "
      f"{len(tumours) * N_DONORS * len(FR) * len(DEPTHS)} mixtures), "
      f"{os.path.getsize(f_out) / 1e6:.0f} MB")
