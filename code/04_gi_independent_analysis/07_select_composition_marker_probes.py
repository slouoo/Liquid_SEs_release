#!/usr/bin/env python
# Original: 215a_marker_probes.py. Role: select composition marker probes.
"""Map CellMethMarker custom markers onto array probes, and see what we already hold.

The composition question needs, per sample, a score for each cell type. The markers give
the regions; the arrays give the measurements. This counts how many array probes fall inside
each cell type's markers, and - the decision that saves two hours of downloading - how many
of those probes are already in the TCGA and CPTAC matrices we extracted for the module work.

Writes ~/GWAS/out/MCP/comp/marker_probes.tsv (probe, cell_type, direction).
"""
import gzip
import os
from collections import defaultdict

import numpy as np
import pandas as pd

CMM = "/data/projectData/GeneomeBrowserData/RRBS/DownloadData"
GI = os.path.expanduser("~/Mscore/GI")
TC = os.path.expanduser("~/GWAS/out/MCP/tcga")
CP = os.path.expanduser("~/GWAS/data/CPTAC")
OUT = os.path.expanduser("~/GWAS/out/MCP/comp")
os.makedirs(OUT, exist_ok=True)

m = pd.read_csv(os.path.join(CMM, "custom_markers(update_20260623).csv"),
                usecols=["seqnames", "start", "end", "target", "direction",
                         "delta_means"], low_memory=False)
m = m.dropna(subset=["seqnames", "start", "end", "target"])
m["start"] = pd.to_numeric(m["start"], errors="coerce")
m["end"] = pd.to_numeric(m["end"], errors="coerce")
m = m.dropna(subset=["start", "end"])
print(f"{len(m):,} custom markers, {m['target'].nunique()} cell/tissue types")
print(m["direction"].value_counts().to_string())

by = defaultdict(list)
for c, s, e, t, d in m[["seqnames", "start", "end", "target", "direction"]].itertuples(
        index=False):
    by[str(c)].append((int(s), int(e), t, d))
starts, ends, meta = {}, {}, {}
for c, v in by.items():
    v.sort()
    starts[c] = np.array([x[0] for x in v])
    ends[c] = np.array([x[1] for x in v])
    meta[c] = [(x[2], x[3]) for x in v]


def assign(chrom, pos):
    """Every marker covering this position (markers of different cell types overlap)."""
    if chrom not in starts:
        return []
    s, e = starts[chrom], ends[chrom]
    j = np.searchsorted(s, pos, side="right")
    out = []
    for k in range(max(0, j - 60), j):        # markers are short; 60 back is ample
        if e[k] >= pos:
            out.append(meta[chrom][k])
    return out


rows = []
for name, f in (("HM450", os.path.join(GI, "HM450.hg19.manifest.tsv.gz")),
                ("EPIC", os.path.join(GI, "EPIC.hg19.manifest.tsv.gz"))):
    n = 0
    with gzip.open(f, "rt") as fh:
        h = fh.readline().rstrip("\n").split("\t")
        ic, ib, ip = h.index("CpG_chrm"), h.index("CpG_beg"), h.index("Probe_ID")
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if p[ic] in ("NA", "") or p[ib] in ("NA", ""):
                continue
            for t, d in assign(p[ic], int(p[ib]) + 1):
                rows.append((p[ip], t, d, name))
                n += 1
    print(f"{name}: {n:,} probe-marker assignments", flush=True)
mp = pd.DataFrame(rows, columns=["probe", "cell_type", "direction", "array"])
mp = mp.drop_duplicates(["probe", "cell_type", "direction"])
mp.to_csv(os.path.join(OUT, "marker_probes.tsv"), sep="\t", index=False)
print(f"\n{mp['probe'].nunique():,} distinct probes fall in a marker")

have_tcga = set(pd.read_csv(os.path.join(TC, "beta_selected.tsv.gz"), sep="\t",
                            usecols=[0], index_col=0).index)
have_cptac = set(pd.read_csv(os.path.join(CP, "cptac_meth.tsv.gz"), sep="\t",
                             usecols=[0], index_col=0).index)
both = have_tcga & have_cptac
print(f"probes already extracted: TCGA {len(have_tcga):,}, CPTAC {len(have_cptac):,}, "
      f"shared {len(both):,}")
mp["in_hand"] = mp["probe"].isin(both)
t = (mp[mp["direction"] == "hypo"].groupby("cell_type")
     .agg(markers_probes=("probe", "nunique"),
          in_hand=("in_hand", "sum")).sort_values("in_hand", ascending=False))
pd.set_option("display.max_rows", 70)
print("\nhypomethylated marker probes per cell type (all arrays vs already extracted):")
print(t.to_string())
t.to_csv(os.path.join(OUT, "marker_probe_counts.tsv"), sep="\t")
