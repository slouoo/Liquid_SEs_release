#!/usr/bin/env python
# Original: clustering.py. Role: assess cpg clustering noise.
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

# cluster the CpGs into groups that could be covered by one fragment
f["newgrp"] = (f.groupby("chr_hg38")["start_hg38"].diff().fillna(1e9) >= READ)
f["grp"] = f["newgrp"].cumsum()
sz = f.groupby("grp").size()
print("fragment-sized clusters: %d, holding %d CpGs" % (len(sz), sz.sum()))
print("  cluster size distribution: %s"
      % sz.value_counts().sort_index().head(6).to_dict())
print("  CpGs that are alone in their cluster: %.1f%%" % (100 * (sz == 1).reindex(
    f["grp"]).mean()))

# effect on a 450-CpG set score: how much slower does noise fall?
m = 450
n_eff_frac = sz.size / sz.sum()          # fraction of independent units among all CpGs
print("\nif a 450-CpG set were drawn at random from this space, the expected number of")
print("independent fragments covering it is about %.0f, against %d CpGs,"
      % (m * n_eff_frac, m))
print("so the noise in a set score is understated by a factor of about %.2f"
      % np.sqrt(1 / n_eff_frac))
