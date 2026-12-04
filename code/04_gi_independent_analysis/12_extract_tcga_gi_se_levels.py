#!/usr/bin/env python
# Original: 230a_se_levels.py. Role: extract tcga gi se levels.
"""Spatial ecotype (SE) abundances for the TCGA GI tumours, from the paper itself.

Figure 7 asked whether within-lineage programme USAGE can be read from methylation. Liquid
EcoTyper reads SE ABUNDANCE, a cross-lineage cell-composition quantity. This series reruns
the Figure 7 chain with SE abundance as the target so the two can be compared.

The bulk deconvolution matrix was withdrawn from SpatialEcoTyper 1.0.5 ("Restrict the use
of deconvolution model"), so nothing is re-deconvolved here. Supplementary Table 13 of
Zhang, Brown, Usmani et al. (Nature 2026) gives the authors own SE1-SE9 abundances for
7,076 TCGA tumours; those are used as they are. LIHC is not in that table, so the SE runs
use four cohorts (COADREAD, ESCA, STAD, PAAD) instead of five.

Writes ~/GWAS/out/MCP/se/se_levels.tsv  (expression sample_id x "se:SE1".."se:SE9")
"""
import os

import pandas as pd

TC = os.path.expanduser("~/GWAS/out/MCP/tcga")
SE = os.path.expanduser("~/GWAS/out/MCP/se")

es = pd.read_csv(os.path.join(TC, "expr_samples.tsv"), sep="\t")
s13 = pd.read_csv(os.path.join(SE, "tcga_se_abundance_S13.tsv"), sep="\t")
s13["key"] = s13["Sample"].str[:15]
es = es[es["TypeID"] == "TP"].copy()
es["key"] = es["sample_id"].str[:15]
m = es.merge(s13, on="key", how="inner")
cols = [f"SE{i}" for i in range(1, 10)]
out = m.set_index("sample_id")[cols].astype(float)
out.columns = [f"se:{c}" for c in cols]
out.to_csv(os.path.join(SE, "se_levels.tsv"), sep="\t", float_format="%.6g")

print(m.groupby("cohort").size().to_string())
print(f"\n{out.shape[0]} tumours x {out.shape[1]} SEs; row sums "
      f"{out.sum(1).min():.3f}-{out.sum(1).max():.3f}")
print("\nmedian abundance per SE, by cohort:")
print(m.groupby("cohort")[cols].median().round(3).to_string())
print("\nSpearman between SEs (pooled):")
print(out.corr(method="spearman").round(2).to_string())
