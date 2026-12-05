#!/usr/bin/env python
"""Extract GSE186458 hg19 methylation at the 38,431 model CpGs.

Each complete .beta file holds 28,217,448 uint8 (methylated, total) pairs in
1-based atlas-index order. The output directory receives atlas_beta.tsv.gz,
atlas_cov.tsv.gz and samples.tsv. Reruns include all complete input files.
"""
import argparse
import re
from pathlib import Path

import numpy as np
import pandas as pd

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--features", type=Path, default=Path("results/02_model_features/model_cpgs.tsv"))
parser.add_argument("--beta-dir", type=Path, default=Path("data/atlas/beta_hg19"))
parser.add_argument("--output-dir", type=Path, default=Path("results/03_atlas_model"))
args = parser.parse_args()
SIZE = 56_434_896

feat = pd.read_csv(args.features, sep="\t")
take = feat["atlas_index"].astype(int).values - 1
files = sorted(path for path in args.beta_dir.glob("*.beta") if path.stat().st_size == SIZE)
if not files:
    parser.error(f"No complete hg19 .beta files found in {args.beta_dir}")
args.output_dir.mkdir(parents=True, exist_ok=True)
print(f"{len(files)} complete .beta files", flush=True)

beta, cov, rows = {}, {}, []
for f in files:
    a = np.memmap(f, dtype=np.uint8, mode="r").reshape(-1, 2)
    sub = np.asarray(a[take])
    tot = sub[:, 1].astype(np.float32)
    b = np.where(tot > 0, sub[:, 0] / np.maximum(tot, 1), np.nan).astype(np.float32)
    name = re.sub(r"^GSM\d+_", "", f.stem)
    if "CNVS" in name:
        group = "cfDNA" if "-cfDNA-" in name else "WBC"
    else:
        group = re.sub(r"-Z0.*$", "", name)
    beta[name], cov[name] = b, tot
    rows.append({"sample": name, "group": group, "median_cov": float(np.median(tot)),
                 "missing": float(np.isnan(b).mean())})

B = pd.DataFrame(beta, index=feat["probe"])
C = pd.DataFrame(cov, index=feat["probe"])
S = pd.DataFrame(rows)
B.to_csv(args.output_dir / "atlas_beta.tsv.gz", sep="\t", float_format="%.4f")
C.to_csv(args.output_dir / "atlas_cov.tsv.gz", sep="\t", float_format="%.0f")
S.to_csv(args.output_dir / "samples.tsv", sep="\t", index=False)
print(S.groupby("group").agg(n=("sample", "size"), median_cov=("median_cov", "median"),
                             missing=("missing", "median")).round(3).to_string())
print(f"wrote {B.shape[0]:,} CpGs x {B.shape[1]} samples to {args.output_dir}")
