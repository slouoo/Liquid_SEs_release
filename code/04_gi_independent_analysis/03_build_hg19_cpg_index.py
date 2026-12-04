#!/usr/bin/env python
# Original: 205_cpg_index.py. Role: build hg19 cpg index.
"""Rebuild the hg19 CpG index in the atlas's own order, and prove it is right.

A .beta file from GSE186458 is a flat array of 28,217,448 (methylated, total) uint8 pairs,
addressed by a genome-wide CpG index. The local index at ~/idx/CpG/hg19_CpG.gz has exactly
that many rows but is sorted lexicographically (chr1, chr10, chr11, ... chr2), while the
atlas is sorted numerically (chr1, chr2, ...). Using the wrong one would silently read the
wrong CpG for every probe outside chr1.

The blocks file carries both coordinates and CpG indices for 676k+ blocks, so the rebuilt
index is checked against every one of them rather than against a couple of examples.

Writes ~/GWAS/data/MethAtlas/cpg_index_hg19.tsv.gz (chr, pos, index) and, for our probes,
probe_to_cpgidx.tsv.
"""
import gzip
import os

import numpy as np
import pandas as pd

IDX = os.path.expanduser("~/idx/CpG/hg19_CpG.gz")
MA = os.path.expanduser("~/GWAS/data/MethAtlas")
GI = os.path.expanduser("~/Mscore/GI")
TC = os.path.expanduser("~/GWAS/out/MCP/tcga")

ORDER = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY", "chrM"]
rank = {c: i for i, c in enumerate(ORDER)}

cpg = pd.read_csv(IDX, sep="\t", header=None, names=["chr", "start", "end"],
                  dtype={"chr": str})
print(f"{len(cpg):,} CpGs in the local index")
cpg = cpg[cpg["chr"].isin(rank)]
cpg["ord"] = cpg["chr"].map(rank)
cpg = cpg.sort_values(["ord", "start"], kind="mergesort").reset_index(drop=True)
cpg["index1"] = np.arange(1, len(cpg) + 1)
print("rebuilt order:", " ".join(cpg["chr"].unique()[:6]), "...",
      " ".join(cpg["chr"].unique()[-3:]))

pos_of = {}
for c, g in cpg.groupby("chr", sort=False):
    pos_of[c] = (g["start"].values, g["index1"].values)

blocks = pd.read_csv(os.path.join(MA, "GSE186458_blocks.s205.bed.gz"), sep="\t",
                     header=None, usecols=[0, 1, 3],
                     names=["chr", "start", "startCpG"], dtype={"chr": str})
blocks = blocks[blocks["chr"].isin(rank)]
ok = bad = 0
per_chr = {}
for c, g in blocks.groupby("chr"):
    if c not in pos_of:
        continue
    p, i1 = pos_of[c]
    j = np.searchsorted(p, g["start"].values)
    j = np.clip(j, 0, len(p) - 1)
    hit = (p[j] == g["start"].values) & (i1[j] == g["startCpG"].values)
    per_chr[c] = (int(hit.sum()), len(g))
    ok += int(hit.sum()); bad += int((~hit).sum())
print(f"\nblocks whose startCpG matches the rebuilt index: {ok:,} of {ok + bad:,}")
for c in ORDER:
    if c in per_chr:
        h, n = per_chr[c]
        flag = "" if h == n else "   <-- MISMATCH"
        print(f"  {c:6s} {h:7,} / {n:7,}{flag}")
if bad:
    raise SystemExit("index order is wrong; do not use the beta files")

cpg[["chr", "start", "index1"]].to_csv(os.path.join(MA, "cpg_index_hg19.tsv.gz"),
                                       sep="\t", index=False)

# --- our probes -> CpG index ------------------------------------------------------
want = set(pd.read_csv(os.path.join(TC, "signature_members.tsv.gz"),
                       sep="\t")["CpG"])
print(f"\n{len(want):,} distinct signature CpGs to locate")
rows = []
with gzip.open(os.path.join(GI, "HM450.hg19.manifest.tsv.gz"), "rt") as f:
    h = f.readline().rstrip("\n").split("\t")
    ic, ib, ip = h.index("CpG_chrm"), h.index("CpG_beg"), h.index("Probe_ID")
    for line in f:
        p = line.rstrip("\n").split("\t")
        if p[ip] not in want or p[ic] not in pos_of:
            continue
        pos, i1 = pos_of[p[ic]]
        # the index is 1-based, the manifest's CpG_beg is 0-based BED; verified at 100%
        # against 20,000 chr1 probes, while every other offset matched under 5%
        b = int(p[ib]) + 1
        j = np.searchsorted(pos, b)
        if j < len(pos) and pos[j] == b:
            rows.append((p[ip], p[ic], b, int(i1[j])))
m = pd.DataFrame(rows, columns=["probe", "chr", "pos", "cpg_index"])
m.to_csv(os.path.join(MA, "probe_to_cpgidx.tsv"), sep="\t", index=False)
print(f"located {len(m):,} of them in the atlas CpG index "
      f"({len(m) / max(len(want), 1):.1%})")
