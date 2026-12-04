#!/usr/bin/env python
# Original: 03b_extract_atlas.py. Role: extract loyfer atlas beta.
"""Methylation of every downloaded GSE186458 sample at the 38,431 Liquid EcoTyper CpGs.

A .beta file is a flat uint8 array of (methylated, total) pairs over the 28,217,448 hg19
CpGs, addressed by the 1-based CpG index (verified in ~/GWAS/Analysis/03_build_hg19_cpg_index.py).
Only complete files (56,434,896 bytes) are read, so this can be rerun while 01_ is still
downloading; each run rewrites the tables from all complete files.

Writes ~/Liquid_SEs/results/03_atlas_model/:
  atlas_beta.tsv.gz  probe x sample, NaN where uncovered
  atlas_cov.tsv.gz   probe x sample, read coverage
  samples.tsv        sample, group (cell type / cfDNA / WBC), median coverage, missing
"""
import os
import re

import numpy as np
import pandas as pd

ROOT = os.path.expanduser("~/Liquid_SEs")
SRC = os.path.join(ROOT, "data", "atlas", "beta_hg19")
OUT = os.path.join(ROOT, "results", "03_atlas_model")
os.makedirs(OUT, exist_ok=True)
SIZE = 56434896

feat = pd.read_csv(os.path.join(ROOT, "results", "02_model_features", "model_cpgs.tsv"), sep="\t")
take = feat["atlas_index"].astype(int).values - 1
files = sorted(f for f in os.listdir(SRC)
               if f.endswith(".beta") and os.path.getsize(os.path.join(SRC, f)) == SIZE)
print(f"{len(files)} complete .beta files", flush=True)

beta, cov, rows = {}, {}, []
for f in files:
    a = np.memmap(os.path.join(SRC, f), dtype=np.uint8, mode="r").reshape(-1, 2)
    sub = np.asarray(a[take])
    tot = sub[:, 1].astype(np.float32)
    b = np.where(tot > 0, sub[:, 0] / np.maximum(tot, 1), np.nan).astype(np.float32)
    name = re.sub(r"^GSM\d+_", "", f[:-5])
    if "CNVS" in name:
        group = "cfDNA" if "-cfDNA-" in name else "WBC"
    else:
        group = re.sub(r"-Z0.*$", "", name)
    beta[name], cov[name] = b, tot
    rows.append({"sample": name, "group": group, "median_cov": float(np.median(tot)),
                 "missing": float(np.isnan(b).mean())})

B = pd.DataFrame(beta, index=feat["probe"])
C = pd.DataFrame(cov, index=feat["probe"])
S = pd.DataFrame(rows)
B.to_csv(os.path.join(OUT, "atlas_beta.tsv.gz"), sep="\t", float_format="%.4f")
C.to_csv(os.path.join(OUT, "atlas_cov.tsv.gz"), sep="\t", float_format="%.0f")
S.to_csv(os.path.join(OUT, "samples.tsv"), sep="\t", index=False)
print(S.groupby("group").agg(n=("sample", "size"), median_cov=("median_cov", "median"),
                             missing=("missing", "median")).round(3).to_string())
print(f"wrote {B.shape[0]:,} CpGs x {B.shape[1]} samples to {OUT}")
