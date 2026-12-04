#!/usr/bin/env python
# Original: 230i_liquid_se_ctdna.py. Role: analyse published liquid se ctdna.
"""How much do the paper's own plasma SE levels track ctDNA?

Supplementary Table 26 of the Liquid EcoTyper paper lists, for 88 melanoma plasma samples,
the liquid SE levels and (for 60) the ctDNA level by targeted sequencing (mean SNV allele
fraction, %). If a liquid SE level is largely a function of tumour content, its clinical
association cannot be read as TME biology without adjusting for ctDNA.

Writes ~/GWAS/out/MCP/se/liquid_se_ctdna_S26.tsv and prints Spearman per SE.
"""
import os

import openpyxl
import pandas as pd
from scipy import stats

X = os.path.expanduser("~/GWAS/data/SpatialEcoTyper/41586_2026_10452_MOESM3_ESM.xlsx")
SE = os.path.expanduser("~/GWAS/out/MCP/se")

wb = openpyxl.load_workbook(X, read_only=True)
rows = [r[1:] for r in wb["Table S26"].iter_rows(values_only=True)]
df = pd.DataFrame(rows[5:], columns=rows[4]).dropna(how="all")
df = df.loc[:, [c for c in df.columns if c is not None]]
df.to_csv(os.path.join(SE, "liquid_se_ctdna_S26.tsv"), sep="\t", index=False)
se = [c for c in df.columns if str(c).startswith("SE")]
df["ct"] = pd.to_numeric(df["ctDNA (%)"], errors="coerce")
for c in se:
    df[c] = pd.to_numeric(df[c], errors="coerce")
d = df[df["ct"].notna()]
print(f"{len(df)} plasma samples, {len(d)} with ctDNA; ctDNA % quartiles "
      f"{d['ct'].quantile([0, .25, .5, .75, 1]).round(2).tolist()}")
print(f"ctDNA < 5%: {(d['ct'] < 5).mean():.0%}, < 1%: {(d['ct'] < 1).mean():.0%}")
for c in se:
    r = stats.spearmanr(d[c], d["ct"])
    print(f"  {c}: range {df[c].min():.3f}-{df[c].max():.3f}, "
          f"Spearman with ctDNA {r.statistic:+.3f} (p={r.pvalue:.2g})")
