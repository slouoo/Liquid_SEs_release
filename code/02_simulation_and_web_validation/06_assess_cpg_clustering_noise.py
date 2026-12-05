#!/usr/bin/env python
"""How much does beta-level mixing understate the noise in a CpG-set score?

Per CpG, mixing beta values and then redrawing Binomial(d, beta_mix) is exactly the
fragment-level process: a read is tumour-derived with probability f and then methylated
with that source's probability, which is a compound binomial and therefore identical to a
binomial at the mixture's beta. What beta-level mixing loses is the correlation between
CpGs that share a read, which makes the noise in a set score fall more slowly than
1/sqrt(m).

This measures how often the model's CpGs could share a read at all.
"""
import numpy as np
import pandas as pd

READ = 150          # typical cfDNA fragment, bp
f = pd.read_csv("results/02_model_features/model_cpgs.tsv", sep="\t")
f = f.sort_values(["chr_hg38", "start_hg38"])
d = f.groupby("chr_hg38")["start_hg38"].diff()
d = d[np.isfinite(d)]
print("distance to the next model CpG on the same chromosome (bp):")
for q in (10, 25, 50, 75, 90):
    print("  %2dth percentile %10.0f" % (q, np.percentile(d, q)))
print("\nshare of model CpGs within %d bp of the next one: %.1f%%"
      % (READ, 100 * (d < READ).mean()))

# Link consecutive CpGs less than one fragment length apart within each chromosome.
f["newgrp"] = (f.groupby("chr_hg38")["start_hg38"].diff().fillna(1e9) >= READ)
f["grp"] = f["newgrp"].cumsum()
sz = f.groupby("grp").size()
print("fragment-sized clusters: %d, holding %d CpGs" % (len(sz), sz.sum()))
print("  cluster size distribution: %s"
      % sz.value_counts().sort_index().head(6).to_dict())
print("  CpGs that are alone in their cluster: %.1f%%" % (100 * (sz == 1).reindex(
    f["grp"]).mean()))

# Scaling the full-space cluster count to m assumes the same clustering density.
m = 450
n_total = int(sz.sum())
n_eff = m * len(sz) / n_total
print(f"\nA {m}-CpG set with the clustering density of the full {n_total:,}-CpG space:")
print(f"  n_eff = m * n_clusters / n_total = {n_eff:.1f}; SD inflation = {np.sqrt(m / n_eff):.3f}×")

# For a uniform sample without replacement, each selected pair has the same
# probability of sharing a cluster. Assume equal CpG variances and perfect
# within-cluster correlation to bound the variance of the unweighted set mean.
p_same = (sz * (sz - 1)).sum() / (n_total * (n_total - 1))
expected_pairs = m * (m - 1) / 2 * p_same
variance_factor = 1 + (m - 1) * p_same
print(f"Uniform random {m}-CpG subset: {expected_pairs:.2f} expected same-cluster pairs.")
print(f"  Pairwise variance inflation = {variance_factor:.2f}×; SD inflation = {np.sqrt(variance_factor):.4f}×.")
