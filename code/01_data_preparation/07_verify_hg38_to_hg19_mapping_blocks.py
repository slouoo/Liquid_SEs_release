#!/usr/bin/env python3
"""Check features in single-CpG GSE186458 blocks and round-trip all model atlas indices.

The GSE186458 block start and the atlas index file's start both give the 1-based C
position. Block CpG indices use [startCpG, endCpG). The block file is an external
input. Use 08_verify_hg38_to_hg19_mapping_exact.py for the archived reference checks.
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd


parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--features", type=Path, default=Path("results/02_model_features/model_cpgs.tsv"))
parser.add_argument("--blocks", type=Path, required=True, help="GSE186458_blocks.s205.bed.gz")
parser.add_argument("--index", type=Path, default=Path("data/atlas/cpg_index_hg19.tsv.gz"))
args = parser.parse_args()

features = pd.read_csv(args.features, sep="\t")
blocks = pd.read_csv(args.blocks, sep="\t", header=None, usecols=range(5),
                     names=["chr", "start", "end", "startCpG", "endCpG"]).sort_values("startCpG")
indices = features["atlas_index"].to_numpy()
candidate = np.searchsorted(blocks["startCpG"], indices, side="right") - 1
hit = blocks.iloc[candidate.clip(min=0)].reset_index(drop=True)
covered = (candidate >= 0) & (indices < hit["endCpG"])
single = covered & (hit["endCpG"] - hit["startCpG"] == 1)
index_ok = features["atlas_index"].eq(hit["startCpG"])
position_ok = features["chr_hg19"].eq(hit["chr"]) & features["pos_hg19"].eq(hit["start"])
exact = (index_ok & position_ok & single).sum()
print(f"Features in single-CpG blocks: {single.sum():,}")
print(f"  Exact atlas index and hg19 chromosome / block start: {exact:,} / {single.sum():,}")

hits = []
for chunk in pd.read_csv(args.index, sep="\t", chunksize=500_000):
    hits.append(chunk.loc[chunk["index1"].isin(indices)])
atlas = pd.concat(hits).set_index("index1", verify_integrity=True).reindex(indices)
matched = ((atlas["chr"].to_numpy() == features["chr_hg19"].to_numpy())
           & (atlas["start"].to_numpy() == features["pos_hg19"].to_numpy()))
print(f"Index-to-position round trip: {matched.sum():,} / {len(features):,}")
if not single.any() or exact != single.sum() or not matched.all():
    raise SystemExit("Coordinate verification failed")
