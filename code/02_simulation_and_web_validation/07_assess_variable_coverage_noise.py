#!/usr/bin/env python
"""Estimate the binomial depth penalty for heterogeneous atlas cfDNA coverage.

At a given methylation probability beta, SD is sqrt(beta * (1 - beta)) / sqrt(depth).
The reported RMS depth factors omit the common beta term. Their ratio is exact
at fixed beta and uses observed coverage rescaled to median depth 10 or 30.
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
    # Coverage below one is floored at one for this depth-factor calculation.
    fixed = 1 / np.sqrt(target)
    variable = np.sqrt(np.mean(1 / dd))
    print("\nrescaled to median %dx: mean %.1f, CpGs with no read %.1f%%" %
          (target, d.mean(), 100 * zero))
    print(f"  Fixed depth factor (1/sqrt(depth)): {fixed:.4f}")
    print(f"  Variable RMS depth factor: {variable:.4f}")
    print(f"  Maximum fixed-depth binomial SD (beta = 0.5): {0.5 * fixed:.4f}")
    print(f"  Variable/fixed SD ratio: {variable / fixed:.2f}× (common sqrt(beta*(1-beta)) cancels)")
