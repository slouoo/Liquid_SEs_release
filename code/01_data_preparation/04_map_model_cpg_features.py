#!/usr/bin/env python
# Original: 02_model_features.py. Role: map model cpg features.
"""The 38,431 CpGs Liquid EcoTyper reads, in every coordinate system we need.

The demo input distributed on the Spatial EcoTyper website
(SKCM_Methylation450_Demo_HM450_subset.tsv) has exactly 38,431 rows, the size of the
model's feature space reported in the paper's Methods. Its coordinates are GRCh38 HM450
CpGs in the zwdzwd InfiniumAnnotation convention (0-based CpG_beg, CpG_end = beg + 2).

This maps them to:
  probe        HM450 probe ID (via the hg38 manifest), to read TCGA 450K
  hg19         chr / 1-based C position (via the hg19 manifest)
  atlas_index  1-based CpG index of the GSE186458 hg19 .beta files

Writes ~/Liquid_SEs/results/02_model_features/model_cpgs.tsv
"""
import gzip
import os

import pandas as pd

ROOT = os.path.expanduser("~/Liquid_SEs")
D = os.path.join(ROOT, "data")
OUT = os.path.join(ROOT, "results", "02_model_features")
os.makedirs(OUT, exist_ok=True)

demo = pd.read_csv(os.path.join(D, "liquidecotyper", "SKCM_Methylation450_Demo_HM450_subset.tsv"),
                   sep="\t", usecols=["chrom", "start", "end"])
print(f"{len(demo):,} model CpGs in the demo input; widths "
      f"{sorted((demo['end'] - demo['start']).unique())}")

# The site's own reference (HM450.hg38.CpGs.txt) lists exactly the model CpGs with probe
# IDs; it is authoritative for the coordinate -> probe mapping.
ref = pd.read_csv(os.path.join(D, "liquidecotyper", "HM450.hg38.CpGs.txt"), sep="\t")
ref = ref.rename(columns={"ProbeID": "probe"})
print(f"{len(ref):,} CpGs in HM450.hg38.CpGs.txt; same set as the demo: "
      f"{set(zip(ref['chrom'], ref['start'])) == set(zip(demo['chrom'], demo['start']))}")
x = demo.merge(ref, on=["chrom", "start", "end"], how="left")
print(f"matched to a probe ID: {x['probe'].notna().sum():,}")

cols = ["CpG_chrm", "CpG_beg", "CpG_end", "Probe_ID"]
m19 = pd.read_csv(os.path.join(D, "ref", "HM450.hg19.manifest.tsv.gz"), sep="\t", usecols=cols)
m19 = m19.dropna(subset=["CpG_chrm"]).rename(
    columns={"Probe_ID": "probe", "CpG_chrm": "chr_hg19", "CpG_beg": "beg_hg19"})
m19["beg_hg19"] = m19["beg_hg19"].astype(int)
x = x.merge(m19[["probe", "chr_hg19", "beg_hg19"]], on="probe", how="left")
x["pos_hg19"] = x["beg_hg19"] + 1           # 1-based C, the atlas index convention
print(f"with hg19 coordinates: {x['pos_hg19'].notna().sum():,}")

idx = pd.read_csv(os.path.join(D, "atlas", "cpg_index_hg19.tsv.gz"), sep="\t",
                  dtype={"chr": str, "start": int, "index1": int})
idx = idx.rename(columns={"chr": "chr_hg19", "start": "pos_hg19", "index1": "atlas_index"})
x["pos_hg19"] = x["pos_hg19"].astype("Int64")
x = x.merge(idx, on=["chr_hg19", "pos_hg19"], how="left")
print(f"found in the atlas CpG index: {x['atlas_index'].notna().sum():,}")

out = x[["chrom", "start", "end", "probe", "chr_hg19", "pos_hg19", "atlas_index"]].rename(
    columns={"chrom": "chr_hg38", "start": "start_hg38", "end": "end_hg38"})
out.to_csv(os.path.join(OUT, "model_cpgs.tsv"), sep="\t", index=False)
print(f"chromosomes: {out['chr_hg38'].nunique()}; "
      f"chrX {int((out['chr_hg38'] == 'chrX').sum())}, chrY {int((out['chr_hg38'] == 'chrY').sum())}")
print("wrote", os.path.join(OUT, "model_cpgs.tsv"))
