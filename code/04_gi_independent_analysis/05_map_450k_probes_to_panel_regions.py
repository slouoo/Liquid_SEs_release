#!/usr/bin/env python
# Original: 203a_probe_to_region.py. Role: map 450k probes to panel regions.
"""Map every HM450 probe onto a gitBS panel region, so array and capture data can meet.

TCGA is 450K beta per probe; the GI plasma data is mHapSuite's mean methylation per capture
region. Neither can be converted into the other, but both can be averaged into the same
67,832 panel regions, and that is the only space a mixture of the two makes sense in.

Writes ~/GWAS/out/MCP/tcga/probe_to_region.tsv (probe, region_index).
"""
import gzip
import os
from collections import defaultdict

import numpy as np
import pandas as pd

GI = os.path.expanduser("~/Mscore/GI")
TC = os.path.expanduser("~/GWAS/out/MCP/tcga")

bed = pd.read_csv(os.path.join(GI, "gitBS_design_region_hg19.bed"), sep="\t",
                  header=None, names=["chr", "start", "end"])
bed["region"] = np.arange(len(bed))
by = defaultdict(list)
for c, s, e, i in bed.itertuples(index=False):
    by[c].append((s, e, i))
for c in by:
    by[c].sort()
st = {c: np.array([x[0] for x in v]) for c, v in by.items()}
en = {c: np.array([x[1] for x in v]) for c, v in by.items()}
ix = {c: np.array([x[2] for x in v]) for c, v in by.items()}

rows = []
with gzip.open(os.path.join(GI, "HM450.hg19.manifest.tsv.gz"), "rt") as f:
    h = f.readline().rstrip("\n").split("\t")
    ic, ib, ip = h.index("CpG_chrm"), h.index("CpG_beg"), h.index("Probe_ID")
    for line in f:
        p = line.rstrip("\n").split("\t")
        c, b = p[ic], p[ib]
        if c in ("NA", "") or b in ("NA", "") or c not in st:
            continue
        b = int(b)
        j = np.searchsorted(st[c], b + 2)
        k = np.searchsorted(en[c], b, side="right")
        if j - k > 0:
            rows.append((p[ip], int(ix[c][k])))
m = pd.DataFrame(rows, columns=["probe", "region"])
m.to_csv(os.path.join(TC, "probe_to_region.tsv"), sep="\t", index=False)
n = m.groupby("region").size()
print(f"{len(m):,} probes map into {n.size:,} of {len(bed):,} panel regions")
print(f"regions with >=2 probes: {int((n >= 2).sum()):,}; >=3: {int((n >= 3).sum()):,}")
