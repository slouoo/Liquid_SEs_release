#!/usr/bin/env python
# Original: snr2.py. Role: assess signal to noise donors.
"""At 2% tumour DNA, how does the tumour's contribution compare with (a) the sampling
error of real EM-seq and (b) the difference between one healthy donor and another?

Our uploaded mixtures contain neither, so the tracking they show is an upper bound.
Sampling noise at CpGs scattered across the genome is taken as independent between CpGs,
which is the favourable assumption for averaging over a CpG set.
"""
import numpy as np
import pandas as pd

A = pd.read_csv("results/03_atlas_model/atlas_beta.tsv.gz", sep="\t", index_col=0)
S = pd.read_csv("results/03_atlas_model/samples.tsv", sep="\t")
T = pd.read_csv("results/03_tcga_skcm/skcm_model_beta.tsv.gz", sep="\t", index_col=0)
cf = S.loc[S["group"] == "cfDNA", "sample"].tolist()
D = A[cf]
ok = np.isfinite(D).all(axis=1) & np.isfinite(T).all(axis=1)
D, tum = D[ok], T[ok].mean(axis=1)
bg = D.mean(axis=1)
donor_sd = D.std(axis=1)                      # real variation between 23 healthy people
print("CpGs used: %d of %d" % (ok.sum(), len(ok)))

for f in (0.02, 0.05):
    sig = f * (tum - bg).abs()
    print("\n--- tumour fraction %.0f%% ---" % (f * 100))
    print("  tumour contribution per CpG     mean %.4f   median %.4f" % (sig.mean(), sig.median()))
    print("  SD between 23 healthy donors    mean %.4f   median %.4f"
          % (donor_sd.mean(), donor_sd.median()))
    print("  CpGs where the tumour moves beta more than one donor SD: %.0f%%"
          % (100 * (sig > donor_sd).mean()))

p = (0.02 * tum + 0.98 * bg).mean()
sig2 = (0.02 * (tum - bg).abs()).mean()
print("\nsampling error of one beta value at depth d, and the signal-to-noise of a")
print("CpG-set score at 2% tumour DNA (signal adds coherently, noise as 1/sqrt(m)):")
print("  depth      per CpG      m=100      m=450")
for depth in (10, 30, 100):
    e = np.sqrt(p * (1 - p) / depth)
    print("  %4dx      %7.4f   %8.2f   %8.2f"
          % (depth, e, sig2 / (e / 10.0), sig2 / (e / np.sqrt(450))))
print("\nfor comparison, the same set score against donor-to-donor variation alone")
print("  (no sequencing noise): %.2f" % (sig2 / (donor_sd.mean() / np.sqrt(450))))
