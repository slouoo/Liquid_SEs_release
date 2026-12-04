#!/usr/bin/env python
# Original: purity_se.py. Role: analyse training purity coupling.
"""SEs are defined on TME cells only, with malignant cells excluded. Does the training
label nevertheless carry tumour purity?

The CpGs of Liquid EcoTyper were selected by contrasting TCGA melanomas with high and low
SE abundance. If SE abundance in bulk tumour is itself a function of how much of the
sample is tumour rather than stroma, those CpGs are selected to separate tumour from TME,
not one ecotype from another.
"""
import numpy as np
import pandas as pd
from scipy import stats

SEs = [f"SE{i}" for i in range(1, 10)]
s = pd.read_csv("results/03_tcga_skcm/skcm_samples.tsv", sep="\t")
print("TCGA SKCM tumours with SE abundance and InfiniumPurify: %d"
      % s[["purity"] + SEs].dropna().shape[0])
print("\nSE abundance against tumour purity (Spearman):")
for c in SEs:
    r = stats.spearmanr(s[c], s["purity"], nan_policy="omit")
    star = " *" if r.pvalue < 0.05 else ""
    print("  %-4s rho %+.3f  p %.1g%s" % (c, r.statistic, r.pvalue, star))

# how much of the between-tumour variance in SE abundance is purity?
ok = s[["purity"] + SEs].dropna()
v = {c: np.corrcoef(stats.rankdata(ok[c]), stats.rankdata(ok["purity"]))[0, 1] ** 2
     for c in SEs}
print("\nshare of the rank variance of each SE explained by purity alone:")
print("  " + "  ".join("%s %.0f%%" % (k, 100 * x) for k, x in v.items()))
print("  median %.0f%%, max %.0f%% (%s)"
      % (100 * np.median(list(v.values())), 100 * max(v.values()),
         max(v, key=v.get)))

# and what the model outputs for pure background versus pure tumour
y = pd.read_csv("data/../results/05_web_runs/LSE_C_results.tsv", sep="\t", index_col=0) \
    if False else None
