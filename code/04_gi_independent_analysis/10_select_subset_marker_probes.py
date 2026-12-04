#!/usr/bin/env python
# Original: 220a_subset_markers.py. Role: select subset marker probes.
"""Derive one-versus-rest markers for the leukocyte subsets CellMethMarker does not resolve.

CellMethMarker stops at "B cells" and "T cells". The modules make claims about Treg, memory
B and naive B, so those need their own markers. GSE167998 has them sorted on EPIC, so the
markers are called here the same way CellMethMarker calls its own: hypomethylated in the
target population relative to every other population, by a wide margin.

Probes are restricted to the 450K set, because the markers have to be measurable in TCGA.

Writes ~/GWAS/out/MCP/comp/subset_markers.tsv (probe, cell_type, delta)
"""
import gzip
import os

import numpy as np
import pandas as pd

SB = os.path.expanduser("~/GWAS/data/SortedBlood")
GI = os.path.expanduser("~/Mscore/GI")
CM = os.path.expanduser("~/GWAS/out/MCP/comp")
MIN_DELTA = 0.20        # target must be this much lower than the closest other population
MAX_TARGET = 0.50       # and hypomethylated in absolute terms
TOP_N = 1500

POP = {
    "Treg": "CD4+ CD25+ CD127-",
    "B-memory": "CD19+ CD27+ B",
    "B-naive": "CD19+ CD27- B",
    "CD4-naive": "CD4+ CD45RA+",
    "CD4-memory": "CD4+ CD45RO+",
    "CD8-naive": "CD8+ CD45RA+",
    "CD8-effector-memory": "CD8+ CD62- CD45RO+",
    "Monocyte": "CD14+ Monocytes",
    "NK": "CD56+ Natural killers",
    "Neutrophil": "negatively selected neutrophils",
    "Eosinophil": "CD15+ CD16- Eosinophils",
    "Basophil": "IgE+ CD123+ Basophils",
}

on450 = set()
with gzip.open(os.path.join(GI, "HM450.hg19.manifest.tsv.gz"), "rt") as f:
    h = f.readline().rstrip("\n").split("\t")
    ip, ic = h.index("Probe_ID"), h.index("CpG_chrm")
    for line in f:
        p = line.rstrip("\n").split("\t")
        if p[ic] not in ("NA", ""):
            on450.add(p[ip])
print(f"{len(on450):,} probes on 450K", flush=True)

sm = pd.read_csv(os.path.join(SB, "GSE167998_samples.tsv"), sep="\t")
sm = sm[sm["sentrix"].notna() & (sm["sentrix"] != "")]
sent2gsm = dict(zip(sm["sentrix"], sm["gsm"]))
smi = sm.set_index("gsm")

parts, cols = [], None
for ch in pd.read_csv(os.path.join(SB, "GSE167998_betas.txt.gz"), sep="\t", index_col=0,
                      chunksize=60000, low_memory=False):
    if cols is None:
        cols = [c for c in ch.columns if "Detection" not in c]
    ch.index = ch.index.astype(str).str.strip('"')
    parts.append(ch.loc[ch.index.isin(on450), cols])
B = pd.concat(parts)
B.columns = [sent2gsm.get(str(c).strip('"').strip(), str(c)) for c in B.columns]
B = B.loc[:, [c for c in B.columns if c.startswith("GSM")]].apply(pd.to_numeric,
                                                                  errors="coerce")
print(f"{B.shape[0]:,} 450K probes x {B.shape[1]} samples", flush=True)

grp = {}
for name, pat in POP.items():
    g = [s for s in B.columns
         if not bool(smi.loc[s, "is_mixture"])
         and pat.lower() in str(smi.loc[s, "source"]).lower()]
    if len(g) >= 3:
        grp[name] = g
    else:
        print(f"  {name}: only {len(g)} samples, skipped")
M = pd.DataFrame({k: B[v].mean(axis=1) for k, v in grp.items()})
M = M.dropna()
print(f"\n{M.shape[1]} populations with >=3 samples, {M.shape[0]:,} usable probes",
      flush=True)

rows = []
for ct in M.columns:
    others = M.drop(columns=[ct])
    margin = others.min(axis=1) - M[ct]          # how far below the closest other
    ok = (margin >= MIN_DELTA) & (M[ct] <= MAX_TARGET)
    sel = margin[ok].nlargest(TOP_N)
    rows.append(pd.DataFrame({"probe": sel.index, "cell_type": ct,
                              "delta": sel.values}))
    print(f"  {ct:22s} {int(ok.sum()):6d} pass, keeping {len(sel)}", flush=True)
S = pd.concat(rows, ignore_index=True)
S.to_csv(os.path.join(CM, "subset_markers.tsv"), sep="\t", index=False,
         float_format="%.4f")
print(f"\nwrote {len(S):,} subset markers over {S['cell_type'].nunique()} populations")
