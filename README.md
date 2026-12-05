# Liquid SEs | Liquid EcoTyper reanalysis

Reanalysis of Liquid EcoTyper in Zhang, Brown, Usmani et al., “Non-invasive profiling of the tumour microenvironment with spatial ecotypes”. [Original study](https://doi.org/10.1038/s41586-026-10452-4)

This repository tests how tumour DNA fraction and blood-cell composition affect plasma spatial ecotype estimates. It combines published melanoma profiles, controlled methylation mixtures and an independent gastrointestinal tumour analysis.

## Reproduce the figures and source data

Run from the repository root with Python 3.9+.

```bash
pip install numpy pandas scipy matplotlib openpyxl
python code/05_figures/generate_figures_and_source_data.py
```

The script writes five PDF/PNG pairs (Figs. 1–2 and Extended Data Figs. 1–3) to `figures/`. It writes 14 CSVs, the unformatted 14-sheet `Source_Data.xlsx` workbook and `numbers.json` to `source_data/`. The same command runs the depth, donor-comparison and SE7 residual analyses.

## Contents

- `data/` contains the published supplementary workbook, simulation designs, web outputs and independent GI analysis tables.
- `code/01_data_preparation/` and `code/02_simulation_and_web_validation/` contain the preparation, simulation and validation scripts. Rebuilding the upstream inputs requires the original server data layout and external references.
- `code/03_published_cohort_reanalysis/` contains the training-purity and SE7 residual analyses.
- The independent GI pipeline documents its TCGA workflow and external inputs. [GI pipeline README](code/04_gi_independent_analysis/README.md)
- `code/05_figures/` contains the figure generator. `figures/` holds its PDF and PNG exports, `source_data/` holds the CSVs and workbook, and `logs/` holds the coordinate and simulation checks.

## Key findings

Plasma SE7 and SE8 track tumour fraction and respond to lymphocyte DNA in tumour-free plasma. At 2% tumour DNA, a 20% lymphocyte spike shifted SE7 and SE8 by 0.76 and 1.14 patient SDs, respectively, compared with spreads of 0.21 and 0.28 SDs across 40 tumours. All eight SEs changed with dilution in directions consistent with the clinical ctDNA associations. In 1,096 gastrointestinal tumours, composition scores predicted SE abundance with median ρ = 0.51 versus 0.40 for SE-selected CpGs. At 5% tumour DNA and 30× depth, median tracking of the composition-adjusted signal was ρ = 0.01.

## Data availability

- GitHub code repository — `https://github.com/slouoo/Liquid_SEs_release`
- Zenodo data archive — `https://doi.org/10.5281/zenodo.24820952`

The Zenodo deposit comprises four archives.

- **Simulation A** contains blood-composition mixtures, `LSE_A.tsv`, the design and returned scores.
- **Simulation C** contains tumour dilution mixtures, `LSE_C.tsv`, the design and returned scores.
- **Simulation D** contains depth and donor replicates, `LSE_D.tsv`, the design and returned scores.
- **Extracted matrices and references** contains 38,431-CpG beta matrices for tumour, healthy plasma and sorted-cell inputs derived from the public datasets below, model-feature tables, HM450 manifests and a snapshot of this repository.

To reproduce the coordinate log, pass the extracted reference directory to the verifier.

```bash
python code/01_data_preparation/08_verify_hg38_to_hg19_mapping_exact.py --reference-root /path/to/04_Extracted_matrices_and_references
```

The distributed hg38 manifest disagrees with the released model interval for `cg13672638`. The verifier prints the counts for all references and returns exit code 1 when it finds a discrepancy.

### Public data not redistributed

The sorted-cell and healthy-plasma WGBS atlas (Loyfer et al., Nature 2023) is public on GEO as **GSE186458**. Download the hg19 `.beta` files for healthy cfDNA and sorted cell types with `code/01_data_preparation/02_fetch_loyfer_atlas_full.sh` or `code/01_data_preparation/03_fetch_loyfer_atlas_priority.sh`.

The Zenodo deposit excludes the original atlas, the sorted EPIC leukocyte reference (**GSE167998**), the methylation capture-panel healthy plasma cohort (**GSE149438**) and TCGA SKCM and gastrointestinal 450K and RNA-seq data (TCGA PanCanAtlas / Firehose).

## Repository tree

    code/
      01_data_preparation/
      02_simulation_and_web_validation/
      03_published_cohort_reanalysis/
      04_gi_independent_analysis/
      05_figures/
    data/
    figures/
    logs/
    source_data/

## Core Code Correspondence Table

| Script / Module | Role | Corresponding Figures & Source Data |
|---|---|---|
| **`01_data_preparation/`**<br>`04_map_model_cpg_features.py`, checks `07–09` | Map 38,431 model CpGs and check coordinate agreement | `04` writes `model_cpgs.tsv`. `logs/verify_coordinates.log` records check `08` against the extracted archive. Check `07` uses external atlas blocks and `09` checks CpG dinucleotides (§§2–3). |
| `05_extract_tcga_skcm_beta.R`, `06_extract_loyfer_atlas_beta.py` (fetchers `01–03`) | Extract TCGA melanoma and GSE186458 atlas methylation matrices | `05` → `skcm_model_beta.tsv.gz`. `06` → `atlas_beta.tsv.gz` (§3). |
| **`02_simulation_and_web_validation/`**<br>`01_build_simulation_inputs_AC.py` | Build blood-composition (A) and tumour-dilution (C) inputs | `LSE_{A,C}.tsv`, `design_{A,C}.tsv`. Set A supports Fig. 1b,c. Set C supports Fig. 2 and ED Fig. 3a,b, and supplies reference profiles for Fig. 1a and ED Fig. 3c. |
| `02_build_depth_simulation_inputs_D.py` | Build three-donor dilution inputs at simulated depths of 30× and 10×, with a noise-free control | `LSE_D.tsv`, `design_D.tsv` (ED Fig. 3c). |
| `03_analyse_web_outputs_AC.py`, `05_compare_22donor_vs_23donor_runs.py` | Summarize A/C outputs and compare the 22- and 23-donor runs | `03` writes A/C summary TSVs. `05` writes `run_comparison_C.csv`. Fig. 2a uses `naive` for the earlier run and `C_tracking.csv` for the current run. The `partial` results support §5. |
| `04_analyse_depth_outputs_D.py` | Compare single-donor tracking with baseline-adjusted tracking of three-donor means | `D_depth_tracking.csv` (ED Fig. 3c), using undiluted tumours from Set C as the reference. |
| `06_assess_cpg_clustering_noise.py` through `09_assess_signal_to_noise_donors.py` | Assess CpG clustering, coverage variability and signal-to-noise ratios | `logs/simulation_realism.log` records steps `06–07` (§4). Steps `08–09` print depth and donor signal-to-noise summaries. |
| **`03_published_cohort_reanalysis/`**<br>`01_analyse_training_purity_coupling.py` | Correlate melanoma SE abundance with tumour purity | `01` prints the correlations. The figure generator writes `training_labels_vs_purity.csv` (ED Fig. 1d). |
| `02_analyse_se7_pc1_residual.py` | Evaluate SE7 and SE8 residuals using full and leave-one-SE-out PC1 | `se7_residual.csv` contains the **leave-one-SE-out** results (§1). The figure generator saves the **full-PC1** AUCs plotted in ED Fig. 1c under `auc_dcb` in `numbers.json`. |
| **`04_gi_independent_analysis/`**<br>Steps `01–22` | Compare CpG and cell-composition models in 1,096 GI tumours and assess dilution. Steps `21–22` separately analyse published melanoma plasma cohorts. | The figure generator exports three panel CSVs from the upstream analyses: `17` → `ED2a_tissue.csv` (tissue), `20` → `ED2b_wgbs_dilution.csv` (WGBS), `19` → `ED2c_panel_dilution.csv` (capture panel). |
| **`05_figures/`**<br>`generate_figures_and_source_data.py` | Generate figures and source data | Figs. 1–2 and ED Figs. 1–3. Outputs include 14 CSVs, the 14-sheet `Source_Data.xlsx` and `numbers.json`. |

**ED** denotes Extended Data. **§** refers to a Supplementary Methods section (plural **§§**). Scripts are under `code/`.
