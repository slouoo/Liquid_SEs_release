# Liquid SEs | Liquid EcoTyper reanalysis

Reanalysis of Liquid EcoTyper in Zhang, Brown, Usmani et al., “Non-invasive profiling of the tumour microenvironment with spatial ecotypes”. [Original study](https://doi.org/10.1038/s41586-026-10452-4)

This repository tests how tumour DNA fraction and blood-cell composition affect plasma spatial ecotype estimates. It combines published melanoma profiles, controlled methylation mixtures and an independent gastrointestinal tumour analysis.

## Reproduce the figures and source data

Run from the repository root with Python 3.9+.

```bash
pip install numpy pandas scipy matplotlib openpyxl
python code/05_figures/generate_figures_and_source_data.py
```

The script writes six PDF/PNG figure pairs (including Supplementary Fig. 1) to `figures/` and 18 CSVs, the unformatted 18-sheet `Source_Data.xlsx` workbook and `numbers.json` (the quoted analysis numbers) to `source_data/`. It also runs the depth, donor-comparison and SE7 residual analyses and the Cohort 2 and Cohort 4 checks behind Supplementary Fig. 1.

## Contents

- `data/` contains the published supplementary workbook, simulation designs, web outputs and independent GI analysis tables.
- `code/01_data_preparation/` and `code/02_simulation_and_web_validation/` contain the preparation, simulation and validation scripts. Rebuilding the upstream inputs requires the original server data layout and external references.
- `code/03_published_cohort_reanalysis/` contains the training-purity and SE7 residual analyses.
- The independent GI pipeline documents its TCGA workflow and external inputs. [GI pipeline README](code/04_gi_independent_analysis/README.md)
- `code/05_figures/` contains the figure generator. `figures/` holds its PDF and PNG exports, `source_data/` holds the CSVs and workbook, and `logs/` holds the original analysis logs.

The generator produces Supplementary Fig. 1 (Cohort 2 within-patient concordance and Cohort 4 sampling-timing audit) with panel data in `source_data/SF1*.csv`. The WashU audit links Table S20 timing and response to Table S26 scores and Table S17 membership. Pre-ICI indicates timing relative to the indexed therapy, including patients with prior immunotherapy.

## Key findings

Plasma SE7 and SE8 track tumour fraction and respond to lymphocyte DNA in tumour-free plasma. At 2% tumour DNA, a 20% lymphocyte spike shifted SE7 and SE8 by 0.76 and 1.14 patient SDs, respectively, compared with spreads of 0.21 and 0.28 SDs across 40 tumours. All eight SEs changed with dilution in directions consistent with the clinical ctDNA associations. In 1,096 gastrointestinal tumours, composition scores predicted SE abundance with median ρ = 0.51 versus 0.40 for SE-selected CpGs. At 5% tumour DNA and 30× depth, median tracking of the composition-adjusted signal was ρ = 0.01.

In the 15 Cohort 2 pairs, seven of eight SEs correlate across patients, yet within-patient plasma–Visium profile concordance has median ρ = −0.024. For the 88 published melanoma plasma profiles versus the pure healthy cfDNA template, median ρ = 0.952 (IQR 0.881–0.976).

Cohort 4 (WashU) included four on-treatment collections (WU1609, WU2130, WU2356 and WU2204) and eight patients shared with Cohort 2. Among the six pre-ICI patients (3 DCB, 3 NDB), SE7, SE8 and reversed SE4 gave AUCs of 0.67, 0.56 and 0.67 (exact P = 0.70, 1.00 and 0.70).

## Data availability

- GitHub code repository — `https://github.com/slouoo/Liquid_SEs_release`
- Zenodo data archive — `https://doi.org/10.5281/zenodo.24820952`

The Zenodo deposit comprises four archives.

- **Simulation A** contains blood-composition mixtures, `LSE_A.tsv`, the design and returned scores.
- **Simulation C** contains tumour dilution mixtures, `LSE_C.tsv`, the design and returned scores.
- **Simulation D** contains depth and donor replicates, `LSE_D.tsv`, the design and returned scores.
- **Extracted matrices and references** contains 38,431-CpG beta matrices for tumour, healthy plasma and sorted-cell inputs derived from the public datasets below, model-feature tables, HM450 manifests and a snapshot of this repository.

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
| **`01_data_preparation/`**<br>`04_map_model_cpg_features.py`, checks `07–09` | Map 38,431 model CpGs and check coordinate agreement | `04` writes `model_cpgs.tsv`. `logs/verify_coordinates.log` records check `07`. Checks `08–09` print separate diagnostics (§§2–3). |
| `05_extract_tcga_skcm_beta.R`, `06_extract_loyfer_atlas_beta.py` (fetchers `01–03`) | Extract TCGA melanoma and GSE186458 atlas methylation matrices | `05` → `skcm_model_beta.tsv.gz`. `06` → `atlas_beta.tsv.gz` (§3). |
| **`02_simulation_and_web_validation/`**<br>`01_build_simulation_inputs_AC.py` | Build blood-composition (A) and tumour-dilution (C) inputs | `LSE_{A,C}.tsv`, `design_{A,C}.tsv`. Set A supports Fig. 1b,c. Set C supports Fig. 2 and ED Fig. 3a,b, and supplies reference profiles for Fig. 1a, ED Fig. 3c and Supplementary Fig. 1a. |
| `02_build_depth_simulation_inputs_D.py` | Build three-donor dilution inputs at simulated depths of 30× and 10×, with a noise-free control | `LSE_D.tsv`, `design_D.tsv` (ED Fig. 3c). |
| `03_analyse_web_outputs_AC.py`, `05_compare_22donor_vs_23donor_runs.py` | Summarize A/C outputs and compare the 22- and 23-donor runs | `03` writes A/C summary TSVs. `05` writes `run_comparison_C.csv`. Fig. 2a uses `naive` for the earlier run and `C_tracking.csv` for the current run. The `partial` results support §5. |
| `04_analyse_depth_outputs_D.py` | Compare single-donor tracking with baseline-adjusted tracking of three-donor means | `D_depth_tracking.csv` (ED Fig. 3c), using undiluted tumours from Set C as the reference. |
| `06_assess_cpg_clustering_noise.py` through `09_assess_signal_to_noise_donors.py` | Assess CpG clustering, coverage variability and signal-to-noise ratios | `logs/simulation_realism.log` records steps `06–07` (§4). Steps `08–09` print depth and donor signal-to-noise summaries. |
| **`03_published_cohort_reanalysis/`**<br>`01_analyse_training_purity_coupling.py` | Correlate melanoma SE abundance with tumour purity | `01` prints the correlations. The figure generator writes `training_labels_vs_purity.csv` (ED Fig. 1d). |
| `02_analyse_se7_pc1_residual.py` | Evaluate SE7 and SE8 residuals using full and leave-one-SE-out PC1 | `se7_residual.csv` contains the **leave-one-SE-out** results (§1). The figure generator saves the **full-PC1** AUCs plotted in ED Fig. 1c under `auc_dcb` in `numbers.json`. |
| **`04_gi_independent_analysis/`**<br>Steps `01–22` | Compare CpG and cell-composition models in 1,096 GI tumours and assess dilution. Steps `21–22` separately analyse published melanoma plasma cohorts. | The figure generator exports three panel CSVs from the upstream analyses: `17` → `ED2a_tissue.csv` (tissue), `20` → `ED2b_wgbs_dilution.csv` (WGBS), `19` → `ED2c_panel_dilution.csv` (capture panel). |
| **`05_figures/`**<br>`generate_figures_and_source_data.py` | Generate figures and source data, including the Cohort 2 and 4 analyses | Figs. 1–2, ED Figs. 1–3 and Supplementary Fig. 1. Outputs include 18 CSVs, `Source_Data.xlsx` and `numbers.json`. |

**ED** denotes Extended Data. **§** refers to a Supplementary Methods section (plural **§§**). Scripts are under `code/`.
