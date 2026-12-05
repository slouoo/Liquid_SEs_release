# UXM markers: evaluated, not used

From https://github.com/nloyfer/UXM_deconv/tree/main/supplemental, the deconvolution
companion to the Loyfer atlas (ref. S3), downloaded 2026-12-02.

- `Markers.U250.hg19.tsv`: 9,538 markers over 40 cell types, hg19, with target and
  direction. The U (hypomethylated in target) markers span 3.4 Mb.
- `Atlas.U25.l4.hg19.tsv`: 25 markers per cell type with the U fraction of each of 36
  cell types.

Kept here so the alternative is ready if it is ever asked for. It is **not** used in the
manuscript: the composition scores of Extended Data Fig. 2 come from CellMethMarker plus
GSE167998, as the Supplementary Methods describe.

## Why not

These markers were designed for WGBS and are short, so an array covers few of them. Only
**1,417 of the 485,577 HM450 probes** fall inside a U marker, and only 22 of the 40 cell
types reach 30 probes. Monocytes and macrophages, a major source of plasma cfDNA, get 13.
CellMethMarker gives 122,051 probes in markers and 54 cell types above the same
threshold, roughly 86 times denser.

## If a referee or the original authors ask for a public-resource version

The better route is not these files but calling 450K-compatible markers from the same
public atlas, so the markers are chosen where the array measures:

1. Read the GSE186458 hg19 .beta files at all 485,577 HM450 probe positions.
   Adapt `code/01_data_preparation/06_extract_loyfer_atlas_beta.py` to use a full-array
   feature table and pass the atlas directory with `--beta-dir`.
2. Call one-versus-rest hypomethylated markers per cell type using the rule applied
   to the 12 leukocyte subsets in `code/04_gi_independent_analysis/10_select_subset_marker_probes.py`.
3. Extract the probes for the TCGA gastrointestinal cohorts with
   `code/04_gi_independent_analysis/08_extract_tcga_gi_marker_beta.R`, then rerun
   `code/04_gi_independent_analysis/17_evaluate_gi_tissue_se_prediction.py` with the resulting composition scores.

Estimated at two to three hours of compute, most of it in step 3.
