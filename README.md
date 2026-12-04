# Liquid SEs | Liquid EcoTyper reanalysis

Reanalysis of Liquid EcoTyper in Zhang, Brown, Usmani et al., “Non-invasive profiling of the tumour microenvironment with spatial ecotypes”. [Original study](https://doi.org/10.1038/s41586-026-10452-4)

This repository tests how tumour DNA fraction and blood-cell composition affect plasma spatial ecotype estimates. It combines published melanoma profiles, controlled methylation mixtures and an independent gastrointestinal tumour analysis.

## Reproduce the figures and source data

Run from the repository root with Python 3.9+.

```bash
pip install numpy pandas scipy matplotlib openpyxl
python code/05_figures/generate_figures_and_source_data.py
```

The script writes five PDF/PNG figure pairs to `figures/` and 19 CSVs, the unformatted 19-sheet `Source_Data.xlsx` workbook and `numbers.json` (the quoted analysis numbers) to `source_data/`. It also runs the depth, donor-comparison and SE7 residual analyses and the Cohort 2 and Cohort 4 checks behind Supplementary Table 1.

## Contents

- `data/` contains the published supplementary workbook, simulation designs, web outputs and independent GI analysis tables.
- `code/01_data_preparation/` and `code/02_simulation_and_web_validation/` contain the preparation, simulation and validation scripts. Rebuilding the upstream inputs requires the original server data layout and external references.
- `code/03_published_cohort_reanalysis/` contains the training-purity and SE7 residual analyses.
- The independent GI pipeline documents its TCGA workflow and external inputs. [GI pipeline README](code/04_gi_independent_analysis/README.md)
- `code/05_figures/` contains the figure generator. `figures/` holds its PDF and PNG exports, `source_data/` holds the CSVs and workbook, and `logs/` holds the original analysis logs.

The generator produces Supplementary Table 1 via `source_data/ST1*.csv`, covering Cohort 2 within-patient concordance, the published plasma comparison with the healthy template, and the Cohort 4 sampling-timing audit. The WashU audit links Table S20 timing and response to Table S26 scores and Table S17 membership. Pre-ICI indicates timing relative to the indexed therapy, including patients with prior immunotherapy.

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
| `code/01_data_preparation/04_map_model_cpg_features.py` (with `07`–`09` checks) | Map and verify the 38,431 model CpGs across GRCh38, HM450, hg19 and atlas index | `model_cpgs.tsv`, `logs/verify_coordinates.log` |
| `code/01_data_preparation/05_extract_tcga_skcm_beta.R`, `06_extract_loyfer_atlas_beta.py` (with `01`–`03` fetchers) | Fetch the public GEO GSE186458 WGBS atlas and extract 38,431-CpG beta matrices for atlas and TCGA SKCM | `atlas_beta.tsv.gz`, `skcm_model_beta.tsv.gz` |
| `code/02_simulation_and_web_validation/01_build_simulation_inputs_AC.py` | Build zero-tumour blood-perturbation (Set A) and 40-tumour dilution (Set C) web inputs | `LSE_A.tsv`, `LSE_C.tsv`, `design_A.tsv`, `design_C.tsv` (Fig. 1b,c; Fig. 2; ED Fig. 3a,b) |
| `code/02_simulation_and_web_validation/02_build_depth_simulation_inputs_D.py` | Build three-donor and finite-depth (30×, 10×) dilution inputs (Set D) | `LSE_D.tsv`, `design_D.tsv` (Extended Data Fig. 3c) |
| `code/02_simulation_and_web_validation/03_analyse_web_outputs_AC.py`, `05_compare_22donor_vs_23donor_runs.py` | Summarize web-server runs and compare 22-donor vs 23-donor partial tracking | `run_comparison_C.csv` (Fig. 2a) |
| `code/02_simulation_and_web_validation/04_analyse_depth_outputs_D.py` | Evaluate single-sample vs baseline-adjusted tracking across depths (Set D) | `D_depth_tracking.csv` (Extended Data Fig. 3c) |
| `code/02_simulation_and_web_validation/06_assess_cpg_clustering_noise.py`–`09_assess_signal_to_noise_donors.py` | Quantify read-level CpG clustering, variable coverage and donor-background SNR | `logs/simulation_realism.log` |
| `code/03_published_cohort_reanalysis/01_analyse_training_purity_coupling.py` | Correlate TCGA SKCM training SE labels with InfiniumPurify tumour purity | `training_labels_vs_purity.csv` (Extended Data Fig. 1d) |
| `code/03_published_cohort_reanalysis/02_analyse_se7_pc1_residual.py` | Evaluate full and leave-one-out PC1 rank residuals of plasma SE7 and SE8 | `se7_residual.csv` (Extended Data Fig. 1c) |
| `code/04_gi_independent_analysis/` (`17_evaluate_gi_tissue_se_prediction.py`, `19_simulate_gi_panel_dilution.py`, `20_simulate_gi_wgbs_dilution.py`, plus steps `01`–`16`, `18`, `21`–`22`) | Independent CpG-level vs 66-score cell-composition validation in 1,096 TCGA GI tumours | `ED2a_tissue.csv`, `ED2b_wgbs_dilution.csv`, `ED2c_panel_dilution.csv` (Extended Data Fig. 2) |
| `code/05_figures/generate_figures_and_source_data.py` | Master script generating the figures and Supplementary Table 1, CSVs and unformatted `Source_Data.xlsx` | **Figs. 1–2, Extended Data Figs. 1–3 and Supplementary Table 1**, `source_data/*.csv`, `source_data/Source_Data.xlsx`, `source_data/numbers.json` |
