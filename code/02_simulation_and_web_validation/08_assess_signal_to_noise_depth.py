#!/usr/bin/env python
# Original: snr.py. Role: assess signal to noise depth.
"""How much of the 2% tumour signal would survive real EM-seq depth?

Our uploaded mixtures are noise-free linear combinations of beta values, so the tracking
they show is an upper bound. This compares, in the same 38,431-CpG space, the size of the
tumour's contribution with the sampling error of a beta value measured at finite depth.

Liquid EcoTyper scores CpG sets (400 sets, ~400-500 CpGs each at initialisation) by
averaging normalised beta over the set, so the comparison is made both per CpG and per set
of size m, for independent CpGs and for CpGs correlated within a set.
"""
import numpy as np
import pandas as pd

SEs = ["SE1", "SE2", "SE3", "SE4", "SE5", "SE7", "SE8", "SE9"]
A = pd.read_csv("results/03_atlas_model/atlas_beta.tsv.gz", sep="\t", index_col=0)
S = pd.read_csv("results/03_atlas_model/samples.tsv", sep="\t")
T = pd.read_csv("results/03_tcga_skcm/skcm_model_beta.tsv.gz", sep="\t", index_col=0)
cf = S.loc[S["group"] == "cfDNA", "sample"]
bg = A[cf].mean(axis=1)
tum = T.mean(axis=1)
ok = np.isfinite(bg) & np.isfinite(tum)
bg, tum = bg[ok], tum[ok]

for f in (0.02, 0.05):
    d = f * (tum - bg).abs()
    print("tumour fraction %.0f%%: |contribution| per CpG, mean %.4f, "
          "75th pct %.4f, 95th pct %.4f"
          % (f * 100, d.mean(), d.quantile(.75), d.quantile(.95)))

print("\nsampling error of one beta value, sqrt(p(1-p)/depth), at p = mean plasma beta:")
p = (0.02 * tum + 0.98 * bg).mean()
for depth in (10, 30, 100, 1000):
    print("  %4dx: %.4f" % (depth, np.sqrt(p * (1 - p) / depth)))

print("\nsignal-to-noise for a CpG-set score at 2% tumour DNA")
print("(signal = mean |contribution| over the set; noise = sampling error / sqrt(m_eff))")
sig = (0.02 * (tum - bg).abs()).mean()
print("  per-CpG signal %.4f" % sig)
hdr = "  m".ljust(8) + "".join(("%dx" % d).rjust(10) for d in (10, 30, 100))
print(hdr)
for m, label in ((1, "1"), (100, "100"), (450, "450"), (450, "450 (r=0.3)")):
    m_eff = m if "r=" not in label else m / (1 + (m - 1) * 0.3)
    row = "  " + label.ljust(12)
    for depth in (10, 30, 100):
        noise = np.sqrt(p * (1 - p) / depth) / np.sqrt(m_eff)
        row += ("%.2f" % (sig / noise)).rjust(10)
    print(row)
print("\nm_eff for 450 CpGs with average within-set correlation 0.3: %.0f"
      % (450 / (1 + 449 * 0.3)))
