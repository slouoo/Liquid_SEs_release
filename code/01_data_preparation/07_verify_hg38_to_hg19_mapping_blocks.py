#!/usr/bin/env python
# Original: verify_exact.py. Role: verify hg38 to hg19 mapping blocks.
"""Zero-tolerance check of the hg38 -> probe -> hg19 -> atlas-index chain.

For blocks spanning exactly one CpG, the block's coordinates and its CpG index pin that
CpG uniquely, so agreement here leaves no slack.
"""
import numpy as np
import pandas as pd

f = pd.read_csv("results/02_model_features/model_cpgs.tsv", sep="\t")
b = pd.read_csv("/data/home/shijiantao/GWAS/data/MethAtlas/GSE186458_blocks.s205.bed.gz",
                sep="\t", header=None, usecols=[0, 1, 2, 3, 4],
                names=["chr", "start", "end", "startCpG", "endCpG"])
b = b.sort_values("startCpG").reset_index(drop=True)
pos = np.searchsorted(b["startCpG"].values, f["atlas_index"].values, side="right") - 1
hit = b.iloc[pos].reset_index(drop=True)
one = (hit["endCpG"].values - hit["startCpG"].values) == 1
print("single-CpG blocks: %d" % one.sum())
exact_idx = f["atlas_index"].values[one] == hit["startCpG"].values[one]
exact_pos = f["pos_hg19"].values[one] == hit["start"].values[one] + 1
print("  atlas index equals the block's single CpG index: %d / %d" % (exact_idx.sum(), one.sum()))
print("  hg19 position equals block start + 1:            %d / %d" % (exact_pos.sum(), one.sum()))
both = exact_idx & exact_pos
print("  both, zero tolerance:                            %d / %d" % (both.sum(), one.sum()))
print("\nend-to-end chain verified with no slack for %d CpGs (%.0f%% of the feature space)"
      % (both.sum(), 100.0 * both.sum() / len(f)))

# distance in CpGs between our index and the block start, for every CpG
off = f["atlas_index"].values - hit["startCpG"].values
idx = pd.read_csv("data/atlas/cpg_index_hg19.tsv.gz", sep="\t",
                  dtype={"chr": str, "start": int, "index1": int})
pos_of = dict(zip(zip(idx["chr"], idx["index1"]), idx["start"]))
# recompute position from the index alone and compare with the manifest position
back = np.array([pos_of.get((c, int(i)), -1) for c, i in zip(f["chr_hg19"], f["atlas_index"])])
print("\nround trip index -> hg19 position agrees with the manifest: %d / %d"
      % ((back == f["pos_hg19"].values).sum(), len(f)))
