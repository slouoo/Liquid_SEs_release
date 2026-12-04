#!/usr/bin/env python
# Original: coverage.py. Role: assess variable coverage noise.
"""Our resampling used one fixed depth for every CpG. Real coverage varies, and because
noise goes as 1/sqrt(depth), variable coverage is noisier than fixed coverage at the same
median. This measures the penalty, using the observed per-CpG coverage of the atlas cfDNA
samples rescaled to a median of 10 and 30.
"""
import numpy as np
import pandas as pd

S = pd.read_csv("results/03_atlas_model/samples.tsv", sep="\t")
C = pd.read_csv("results/03_atlas_model/atlas_cov.tsv.gz", sep="\t", index_col=0)
cf = S.loc[S["group"] == "cfDNA", "sample"].tolist()
cov = C[cf].values.ravel()
cov = cov[np.isfinite(cov)]
print("atlas cfDNA per-CpG coverage: median %.0f, mean %.0f, 10th pct %.0f, 1st pct %.0f"
      % (np.median(cov), cov.mean(), np.percentile(cov, 10), np.percentile(cov, 1)))

for target in (10, 30):
    d = cov * (target / np.median(cov))
    zero = (d < 0.5).mean()
    dd = np.clip(d, 1, None)
    # noise in a set score goes as the root mean of 1/depth over the set
    fixed = 1 / np.sqrt(target)
    variable = np.sqrt(np.mean(1 / dd))
    print("\nrescaled to median %dx: mean %.1f, CpGs with no read %.1f%%" %
          (target, d.mean(), 100 * zero))
    print("  noise per CpG, fixed depth   %.4f" % fixed)
    print("  noise per CpG, observed spread %.4f  (%.2fx worse)"
          % (variable, variable / fixed))
