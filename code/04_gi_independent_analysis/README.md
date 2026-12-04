# Independent CpG-level analysis in TCGA gastrointestinal tumours (Extended Data Fig. 2)

These scripts produce the three tables that Extended Data Fig. 2 is drawn from
(`../../data/tissue_se.tsv`, `wgbs_dilution.tsv`, `panel_dilution.tsv`) and the
plasma-versus-ctDNA numbers behind Extended Data Fig. 1 and the opening paragraph.

They were written for a separate project and run on its directory layout
(`~/GWAS/Analysis` for code, `~/GWAS/out/MCP/...` for outputs, `~/KnowledgeBase` for the
TCGA Firehose data). They are provided with updated filenames, so paths inside them refer to
that layout rather than to this folder. Nothing in the main figures depends on them: Fig. 1
and Fig. 2 come from `../05_figures/generate_figures_and_source_data.py` and the web-server outputs.

## Order

| Script | What it does |
|---|---|
| `02_export_tcga_gi_expression.R` | export the TCGA GI expression cohorts |
| `03_build_hg19_cpg_index.py` | rebuild and verify the hg19 genome-wide CpG index |
| `04_fetch_gi_cfdna_atlas.py` | fetch the GSE186458 cell types used as the cfDNA background (GEO GSE186458) |
| `05_map_450k_probes_to_panel_regions.py`, `06_extract_tcga_gi_panel_region_beta.R` | map 450K probes into the capture-panel regions and average |
| `07_select_composition_marker_probes.py`, `08_extract_tcga_gi_marker_beta.R`, `09_compute_cell_composition_scores.py`, `10_select_subset_marker_probes.py`, `11_extract_tcga_gi_subset_beta.R` | cell-composition marker probes, their TCGA betas, and the 66 composition scores |
| `12_extract_tcga_gi_se_levels.py` | SE abundances for the TCGA GI tumours, taken from Supplementary Table 13 of the paper |
| `13_run_tcga_gi_se_dmp.R` -> `14_select_loco_se_cpgs.py` -> `15_extract_tcga_gi_se_cpg_beta.R` (`16_run_se_cpg_selection_pipeline.sh` runs all three) | per-cohort differential methylation by SE abundance, leave-one-cohort-out CpG selection, beta extraction |
| `17_evaluate_gi_tissue_se_prediction.py` | Extended Data Fig. 2a: SE abundance from methylation, against the composition-only baseline |
| `18_build_gi_residual_targets.py` | the target table (SE abundance, and SE abundance with composition removed) |
| `19_simulate_gi_panel_dilution.py` | Extended Data Fig. 2c: dilution into 46 real healthy plasma samples, capture-panel regions |
| `20_simulate_gi_wgbs_dilution.py` | Extended Data Fig. 2b: per-CpG dilution into synthetic healthy cfDNA |
| `21_analyse_published_liquid_se_ctdna.py` | liquid SE levels against ctDNA in Supplementary Table 26 |
| `22_analyse_published_liquid_se_confounding.py` | the one-axis structure of the published plasma output, and what carries the ICI prediction |

`01_download_parallel_helper.sh` is the parallel range downloader `04_fetch_gi_cfdna_atlas.py` uses.

## Data these scripts need, which is not in this folder

- TCGA Firehose 450K and expression, and InfiniumPurify estimates (`~/KnowledgeBase`).
- The methylation capture-panel plasma cohort GSE149438, used for the 46 healthy plasma
  samples in Extended Data Fig. 2c.
- CellMethMarker cell-type marker regions, and the sorted leukocyte subsets of GSE167998.
- GSE186458 .beta files (public, GEO; Loyfer et al. 2023).
