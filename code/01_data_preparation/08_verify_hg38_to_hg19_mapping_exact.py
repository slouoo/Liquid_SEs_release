#!/usr/bin/env python
# Original: verify_exact2.py. Role: verify hg38 to hg19 mapping exact.
"""Pin down the coordinate conventions, then test the mapping with no slack."""
import gzip

import numpy as np
import pandas as pd

idx = pd.read_csv("data/atlas/cpg_index_hg19.tsv.gz", sep="\t",
                  dtype={"chr": str, "start": int, "index1": int})
b = pd.read_csv("/data/home/shijiantao/GWAS/data/MethAtlas/GSE186458_blocks.s205.bed.gz",
                sep="\t", header=None, usecols=[0, 1, 2, 3, 4],
                names=["chr", "start", "end", "startCpG", "endCpG"])
print("index file, first rows:")
print(idx.head(3).to_string(index=False))
print("\nblocks file, first rows:")
print(b.head(3).to_string(index=False))

# what position does the index give for the CpG indices the first blocks name?
for i in range(3):
    r = b.iloc[i]
    sub = idx[(idx["index1"] >= r["startCpG"]) & (idx["index1"] < r["endCpG"])]
    print("\nblock %s:%d-%d  CpGs %d..%d  -> index positions %s"
          % (r["chr"], r["start"], r["end"], r["startCpG"], r["endCpG"] - 1,
             list(sub["start"].values[:6])))

f = pd.read_csv("results/02_model_features/model_cpgs.tsv", sep="\t")
bs = b.sort_values("startCpG").reset_index(drop=True)
pos = np.searchsorted(bs["startCpG"].values, f["atlas_index"].values, side="right") - 1
hit = bs.iloc[pos].reset_index(drop=True)
one = (hit["endCpG"].values - hit["startCpG"].values) == 1
off = f["pos_hg19"].values[one] - hit["start"].values[one]
print("\nsingle-CpG blocks: offset of our position from the block start")
print(pd.Series(off).value_counts().head(5).to_string())
