#!/usr/bin/env python
"""One target table for the dilution runs, on the four cohorts the SE table covers.

  se:SEk          SE abundance as published (Supplementary Table 13)
  se_cres:SEk     the same with the 10 leading composition PCs regressed out within cohort,
                  i.e. the part of SE abundance that cell composition does not explain
  biological:CMk  biological programme scores on the same tumours and folds
  artefact:CMk    artefact-control programme scores on the same tumours and folds

Writes results/gi/se/all_targets.tsv
"""
import os

import numpy as np
import pandas as pd

TC = os.environ.get("GI_TCGA_DIR", "results/gi/tcga")
CM = os.environ.get("GI_COMPOSITION_DIR", "results/gi/comp")
SE = os.environ.get("GI_SE_DIR", "results/gi/se")
COHORTS = ["COADREAD", "ESCA", "STAD", "PAAD"]
NPC = 10

es = pd.read_csv(os.path.join(TC, "expr_samples.tsv"), sep="\t").set_index("sample_id")
se = pd.read_csv(os.path.join(SE, "se_levels.tsv"), sep="\t", index_col=0)
mod = pd.read_csv(os.path.join(TC, "module_levels.tsv"), sep="\t", index_col=0)
C = pd.read_csv(os.path.join(CM, "composition_scores.tsv"), sep="\t", index_col=0)
ids = [i for i in se.index if i in mod.index and i in C.index]
coh = es.loc[ids, "cohort"]
assert coh.isin(COHORTS).all()

Cc = C.loc[ids].values
Cc = Cc - Cc.mean(0)
u, sv, _ = np.linalg.svd(Cc, full_matrices=False)
Cpc = u[:, :NPC] * sv[:NPC]

cres = pd.DataFrame(np.nan, index=ids, columns=[c.replace("se:", "se_cres:") for c in se.columns])
for g in COHORTS:
    k = (coh == g).values
    A = np.column_stack([np.ones(k.sum()), Cpc[k]])
    for c in se.columns:
        y = se.loc[ids, c].values[k]
        b, *_ = np.linalg.lstsq(A, y, rcond=None)
        cres.loc[np.array(ids)[k], c.replace("se:", "se_cres:")] = y - A @ b

out = pd.concat([se.loc[ids], cres, mod.loc[ids]], axis=1)
out.to_csv(os.path.join(SE, "all_targets.tsv"), sep="\t", float_format="%.6g")
print(f"{len(ids)} tumours; {out.shape[1]} targets "
      f"({', '.join(sorted({c.split(':')[0] for c in out.columns}))})")
print(coh.value_counts().to_string())
