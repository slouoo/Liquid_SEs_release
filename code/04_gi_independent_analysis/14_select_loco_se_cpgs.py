#!/usr/bin/env python
# Original: 230c_se_loco_select.py. Role: select loco se cpgs.
"""Re-select each SE's CpGs once per leave-one-cohort-out fold (SE version of 200c_).

Four cohorts, so each fold selects from three. 200c_ required sign agreement in 3 of 4
training cohorts (at most one dissent); the same rule here is 2 of 3.

Usage: 14_select_loco_se_cpgs.py [--dmp DIR] [--out DIR]
Writes <out>/fold_<cohort>.tsv.gz (module, CpG, sign) and <out>/cpgs.txt
"""
import argparse
import os

import numpy as np
import pandas as pd
from scipy import stats

SE = os.path.expanduser("~/GWAS/out/MCP/se")
COHORTS = ["COADREAD", "ESCA", "STAD", "PAAD"]
N = {"COADREAD": 369, "ESCA": 184, "STAD": 372, "PAAD": 178}

ap = argparse.ArgumentParser()
ap.add_argument("--dmp", default=os.path.join(SE, "dmp"))
ap.add_argument("--out", default=os.path.join(SE, "loco"))
ap.add_argument("--delta", type=float, default=0.1)
ap.add_argument("--p", type=float, default=0.05)
ap.add_argument("--top", type=int, default=5000)
ap.add_argument("--min-consistent", type=int, default=2)   # of the three training cohorts
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)

D, Z = {}, {}
for g in COHORTS:
    t = pd.read_csv(os.path.join(a.dmp, f"{g}.tsv.gz"), sep="\t", index_col=0)
    D[g] = t[[c for c in t.columns if c.endswith("__d")]]
    Z[g] = t[[c for c in t.columns if c.endswith("__z")]]
    D[g].columns = [c[:-3] for c in D[g].columns]
    Z[g].columns = [c[:-3] for c in Z[g].columns]
cpgs = D[COHORTS[0]].index
for g in COHORTS[1:]:
    cpgs = cpgs.intersection(D[g].index)
targets = list(D[COHORTS[0]].columns)
print(f"{len(cpgs):,} CpGs, {len(targets)} targets", flush=True)

union = set()
for held in COHORTS:
    tr = [g for g in COHORTS if g != held]
    w = np.array([np.sqrt(N[g]) for g in tr])
    recs = []
    for cm in targets:
        z = np.column_stack([Z[g][cm].reindex(cpgs).values for g in tr])
        d = np.column_stack([D[g][cm].reindex(cpgs).values for g in tr])
        ok = np.isfinite(z).all(1) & np.isfinite(d).all(1)
        zc = (z[ok] * w).sum(1) / np.sqrt((w ** 2).sum())
        dm = d[ok].mean(1)
        cons = (np.sign(d[ok]) == np.sign(dm)[:, None]).sum(1)
        pc = 2 * stats.norm.sf(np.abs(zc))
        idx = np.where(ok)[0]
        for sign in (1, -1):
            m = (pc < a.p) & (np.sign(dm) == sign) & (np.abs(dm) > a.delta) & \
                (cons >= a.min_consistent)
            cand = idx[m]
            sel = cand[np.argsort(-np.abs(dm[m]))[:a.top]]
            if len(sel):
                recs.append(pd.DataFrame({"module": cm, "CpG": cpgs[sel], "sign": sign}))
    r = pd.concat(recs, ignore_index=True)
    r.to_csv(os.path.join(a.out, f"fold_{held}.tsv.gz"), sep="\t", index=False)
    union |= set(r["CpG"])
    n = r.groupby("module").size()
    print(f"held out {held:9s}: {len(r):,} target-CpG pairs, "
          f"{int((n >= 1000).sum())} of {len(targets)} targets reach 1,000", flush=True)
    print("   " + "  ".join(f"{k.split(':')[-1]}={v}" for k, v in n.items()), flush=True)
with open(os.path.join(a.out, "cpgs.txt"), "w") as f:
    f.write("\n".join(sorted(union)))
print(f"\nunion over folds: {len(union):,} CpGs to extract")
