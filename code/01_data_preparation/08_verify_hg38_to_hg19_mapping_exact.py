#!/usr/bin/env python3
"""Verify all released model CpGs against both HM450 manifests and the hg19 atlas index.

A discrepancy is reported for each affected reference, and any discrepancy returns exit code 1.

Run with --reference-root pointing to the extracted 04_Extracted_matrices_and_references
directory, or set LIQUID_SE_REFERENCE_ROOT. The GRCh38 intervals and manifest CpG_beg
are 0-based. pos_hg19, the index-file start and the atlas index are 1-based.
"""
import argparse
import os
from pathlib import Path

import pandas as pd


def check(label, expected, observed):
    """Compare the two tables one-to-one and retain each model feature's result."""
    key, *coordinates = expected.columns
    expected = expected.set_index(key, verify_integrity=True)
    observed = observed[[key, *coordinates]]
    duplicate = observed.duplicated(key, keep=False) | observed.duplicated(coordinates, keep=False)
    extra = ~observed[key].isin(expected.index)
    reference = observed.loc[~duplicate].set_index(key)
    matches = expected.eq(reference.reindex(expected.index)).fillna(False).all(axis=1)
    print(f"{label}: {matches.sum():,} / {len(expected):,}")
    if duplicate.any() or extra.any():
        print(f"  Ambiguous reference rows: {duplicate.sum():,}; unexpected reference rows: {extra.sum():,}")
    for item in expected.index[~matches][:5]:
        want = ", ".join(map(str, expected.loc[item]))
        actual = ", ".join(map(str, reference.loc[item])) if item in reference.index else "missing or ambiguous"
        print(f"  {item} | model: {want} | reference: {actual}")
    return matches.reset_index(drop=True), not (duplicate.any() or extra.any())


def verify(root):
    ref = root / "reference_files"
    model = pd.read_csv(root / "02_model_features" / "model_cpgs.tsv", sep="\t")
    hg38 = ["chr_hg38", "start_hg38", "end_hg38"]
    hg19 = ["chr_hg19", "pos_hg19"]
    keys = [["probe"], hg38, hg19, ["atlas_index"]]
    if len(model) != 38_431 or model[["probe", *hg38, *hg19, "atlas_index"]].isna().any().any():
        raise ValueError("Expected 38,431 complete model-feature records")
    for key in keys:
        if model.duplicated(key).any():
            raise ValueError(f"Non-unique model key: {key}")
    print(f"Model CpGs with unique probes, GRCh38 intervals, hg19 positions and atlas indices: {len(model):,}")

    sites = pd.read_csv(ref / "liquidecotyper" / "HM450.hg38.CpGs.txt", sep="\t").rename(
        columns=dict(zip(["ProbeID", "chrom", "start", "end"], ["probe", *hg38])))
    checks = [check("HM450.hg38.CpGs.txt | probe and GRCh38 interval", model[["probe", *hg38]], sites)]

    for build in ("hg38", "hg19"):
        name = f"HM450.{build}.manifest.tsv.gz"
        manifest = pd.read_csv(ref / name, sep="\t", usecols=["Probe_ID", "CpG_chrm", "CpG_beg", "CpG_end"],
                               dtype={"CpG_beg": "Int64", "CpG_end": "Int64"})
        manifest = manifest[manifest["Probe_ID"].isin(model["probe"])].copy()
        manifest = manifest.rename(columns={"Probe_ID": "probe", "CpG_chrm": f"chr_{build}"})
        if build == "hg38":
            manifest = manifest.rename(columns={"CpG_beg": "start_hg38", "CpG_end": "end_hg38"})
            checks.append(check(f"{name} | probe and GRCh38 interval", model[["probe", *hg38]], manifest))
        else:
            manifest["pos_hg19"] = manifest["CpG_beg"] + 1
            checks.append(check(f"{name} | probe and hg19 C position (CpG_beg + 1)",
                                model[["probe", *hg19]], manifest))

    # Scan the whole index in bounded memory. Include hits in either direction so an
    # alternative index for a model position (or position for a model index) also fails.
    positions = pd.MultiIndex.from_frame(model[hg19])
    found = []
    for chunk in pd.read_csv(ref / "cpg_index_hg19.tsv.gz", sep="\t", chunksize=500_000):
        subset = chunk.loc[chunk["index1"].isin(model["atlas_index"]) | chunk["start"].isin(model["pos_hg19"])]
        position_hit = pd.MultiIndex.from_frame(subset[["chr", "start"]]).isin(positions)
        found.append(subset.loc[position_hit | subset["index1"].isin(model["atlas_index"])])
    atlas = pd.concat(found, ignore_index=True).rename(
        columns={"chr": "chr_hg19", "start": "pos_hg19", "index1": "atlas_index"})
    checks.append(check("cpg_index_hg19.tsv.gz | atlas index and hg19 C position",
                        model[["atlas_index", *hg19]], atlas))
    exact = pd.concat([matched for matched, unique in checks], axis=1).all(axis=1)
    print(f"End-to-end exact matches: {exact.sum():,} / {len(model):,} ({exact.mean():.4%})")
    return exact.all() and all(unique for matched, unique in checks)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference-root", type=Path, default=os.environ.get("LIQUID_SE_REFERENCE_ROOT", "."),
                        help="extracted archive directory containing 02_model_features/ and reference_files/")
    raise SystemExit(0 if verify(parser.parse_args().reference_root) else 1)
