#!/usr/bin/env python
# Original: 206_fetch_atlas.py. Role: fetch gi cfdna atlas.
"""Fetch the atlas cell types we need, keeping only our CpGs.

A .beta file is 56 MB of uint8 pairs over all 28.2 million hg19 CpGs; we want 32,841 of
them. Rather than keep 6 GB of atlas on disk, each sample is downloaded, sampled at those
positions, and deleted. NCBI gives this machine ~50 KB/s per connection, so the download
itself goes through 01_download_parallel_helper.sh with twelve ranges in flight.

Cell types are chosen to cover three things: the lineages the modules are built from
(T, B, myeloid, fibroblast, endothelium), a pericyte stand-in (smooth muscle - the atlas has
no pericyte, and vSMC is its closest relative), and enough of the rest of the body that
"which cell type does this signature point at" has alternatives to point at. The GI
epithelia are in because the artefact family's Doublet-Epithelial modules predict them.

Writes ~/GWAS/data/MethAtlas/atlas_beta.tsv.gz and atlas_cov.tsv.gz (CpG x sample).
"""
import os
import subprocess
import sys

import numpy as np
import pandas as pd

MA = os.path.expanduser("~/GWAS/data/MethAtlas")
PGET = os.path.join(os.path.dirname(__file__), "01_download_parallel_helper.sh")
N_REP = int(sys.argv[1]) if len(sys.argv) > 1 else 2

WANT = [
    # the module lineages
    "Blood-B", "Blood-B-Mem",
    "Blood-T-CD4", "Blood-T-CD8", "Blood-T-Naive-CD4", "Blood-T-Naive-CD8",
    "Blood-T-EffMem-CD4", "Blood-T-Eff-CD8", "Blood-T-CenMem-CD4",
    "Blood-NK", "Blood-Monocytes", "Blood-Granulocytes",
    "Lung-Interstitial-Macrophages", "Lung-Alveolar-Macrophages",
    "Colon-Macrophages", "Liver-Macrophages",
    "Heart-Fibroblasts", "Colon-Fibroblasts", "Dermal-Fibroblasts",
    "Aorta-Endothel", "Saphenous-Vein-Endothel", "Lung-Alveolar-Endothel",
    "Kidney-Tubular-Endothel", "Liver-Endothelium",
    # no pericyte in the atlas; vascular smooth muscle is the nearest relative
    "Aorta-Smooth-Muscle", "Coronary-Artery-Smooth-Muscle", "Bladder-Smooth-Muscle",
    # epithelia of the training cohorts' organs, and the Doublet-Epithelial control
    "Colon-Left-Epithelial", "Colon-Right-Epithelial", "Gastric-body-Epithelial",
    "Gastric-antrum-Epithelial", "Esophagus-Epithelial", "Pancreas-Duct",
    "Pancreas-Acinar", "Liver-Hepatocytes", "Small-int-Epithelial",
    "Lung-Alveolar-Epithelial", "Lung-Bronchus-Epithelial",
    # background, so specificity has something to be specific against
    "Adipocytes", "Cortex-Neuron", "Heart-Cardiomyocyte", "Kidney-Tubular-Epithelial",
    "Thyroid-Epithelial", "Prostate-Epithelial", "Breast-Luminal-Epithelial",
    "Bladder-Epithelial", "Bone_marrow-Erythrocyte_progenitors",
]

fl = pd.read_csv(os.path.join(MA, "filelist.txt"), sep="\t")
fl = fl[fl["Type"] == "BETA"].copy()
fl["gsm"] = fl["Name"].str.extract(r"^(GSM\d+)_")
fl["label"] = fl["Name"].str.replace(r"^GSM\d+_", "", regex=True) \
                        .str.replace(r"\.beta$", "", regex=True)
fl["cell"] = fl["label"].str.replace(r"-Z0.*$", "", regex=True)
fl = fl[~fl["label"].str.contains("hg38")]           # the cfDNA/WBC arm is hg38
sel = (fl[fl["cell"].isin(WANT)].sort_values(["cell", "Name"])
       .groupby("cell").head(N_REP).reset_index(drop=True))
missing = sorted(set(WANT) - set(sel["cell"]))
print(f"{len(sel)} files over {sel['cell'].nunique()} cell types"
      + (f"; not found: {missing}" if missing else ""), flush=True)

m = pd.read_csv(os.path.join(MA, "probe_to_cpgidx.tsv"), sep="\t")
take = m["cpg_index"].values - 1                      # the file is 0-based on disk
order = np.argsort(take)
take_sorted = take[order]
probes = m["probe"].values[order]

beta, cov = {}, {}
tmp = os.path.join(MA, "_tmp.beta")
for i, r in sel.iterrows():
    url = (f"https://ftp.ncbi.nlm.nih.gov/geo/samples/{r['gsm'][:-3]}nnn/"
           f"{r['gsm']}/suppl/{r['Name']}")
    rc = subprocess.run([PGET, url, tmp, "12"], capture_output=True, text=True)
    if rc.returncode != 0:
        print(f"  FAILED {r['label']}: {rc.stdout.strip()} {rc.stderr.strip()}",
              flush=True)
        continue
    a = np.fromfile(tmp, dtype=np.uint8).reshape(-1, 2)
    sub = a[take_sorted]
    tot = sub[:, 1].astype(np.float32)
    b = np.where(tot > 0, sub[:, 0] / np.maximum(tot, 1), np.nan)
    beta[r["label"]] = b
    cov[r["label"]] = tot
    os.remove(tmp)
    print(f"  [{i + 1}/{len(sel)}] {r['label']:46s} "
          f"median coverage {np.median(tot):.0f}, {np.isnan(b).mean():.1%} missing",
          flush=True)

B = pd.DataFrame(beta, index=probes)
C = pd.DataFrame(cov, index=probes)
B.to_csv(os.path.join(MA, "atlas_beta.tsv.gz"), sep="\t", float_format="%.4f")
C.to_csv(os.path.join(MA, "atlas_cov.tsv.gz"), sep="\t", float_format="%.0f")
print(f"\nwrote {B.shape[0]:,} CpGs x {B.shape[1]} samples")
