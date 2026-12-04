# Liquid SEs | Matters Arising

Reanalysis of Liquid EcoTyper in Zhang, Brown, Usmani et al., “Non-invasive profiling of the tumour microenvironment with spatial ecotypes”. [Original study](https://doi.org/10.1038/s41586-026-10452-4)

This repository tests how tumour DNA fraction and blood-cell composition affect plasma spatial ecotype estimates. It combines published melanoma profiles, controlled methylation mixtures and an independent gastrointestinal tumour analysis.

## Reproduce the figures and source data

From the repository root, run the figure generator with NumPy, pandas, SciPy, Matplotlib and openpyxl installed. The release figures use Arial.

```powershell
& 'D:\Program\anaconda\python.exe' code/05_figures/generate_figures_and_source_data.py
```

The command reads the bundled inputs in `data/` and produces six PDF/PNG figure pairs, all 18 panel CSVs, the unformatted `source_data/Source_Data.xlsx` workbook and `manuscript/numbers.json`. It runs the depth, donor-comparison and SE7 residual analyses and computes the Cohort 2 and Cohort 4 results for Extended Data Fig. 4.

## Manuscript editions

- **Split submission.** The main manuscript contains Figs. 1–2. Supplementary Information contains Sections 1–7, Extended Data Figs. 1–4 and the supplementary references. [Main manuscript (Word)](manuscript/MA_main.docx) · [Supplementary Information (Word)](manuscript/Supplementary_Information.docx) · [Supplementary Information (PDF)](manuscript/Supplementary_Information.pdf)
- **Combined review.** The complete manuscript presents the main text, all six figures with their legends, and the supplementary sections and references in one file. [Complete manuscript (Word)](manuscript/Complete_Manuscript.docx) · [Complete manuscript (PDF)](manuscript/Complete_Manuscript.pdf)

## Contents

- `data/` contains the published supplementary workbook, simulation designs, web outputs and independent GI analysis tables.
- `code/01_data_preparation/` and `code/02_simulation_and_web_validation/` contain the preparation, simulation and validation scripts. Rebuilding the upstream inputs requires the original server data layout and external references.
- `code/03_published_cohort_reanalysis/` contains the training-purity and SE7 residual analyses.
- The independent GI pipeline documents its TCGA workflow and external inputs. [GI pipeline README](code/04_gi_independent_analysis/README.md)
- `code/05_figures/` contains the figure generator. `figures/` holds its PDF and PNG exports, `source_data/` holds the CSVs and workbook, and `logs/` holds the original analysis logs.
- `manuscript/` contains the Markdown sources, Word manuscripts and [data access request](manuscript/Data_access_request.docx).

Extended Data Fig. 4 compares paired plasma and tumour Visium profiles with plasma and healthy-template profiles. The WashU audit links Table S20 timing and response to Table S26 scores and Table S17 membership. Pre-ICI indicates timing relative to the indexed therapy, including patients with prior immunotherapy.

## Key findings

Plasma SE7 and SE8 track tumour fraction and respond to lymphocyte DNA in tumour-free plasma. At 2% tumour DNA, a 20% lymphocyte spike shifted SE7 and SE8 by 0.76 and 1.14 patient SDs, respectively, compared with spreads of 0.21 and 0.28 SDs across 40 tumours. All eight SEs changed with dilution in directions consistent with the clinical ctDNA associations. In 1,096 gastrointestinal tumours, composition scores predicted SE abundance with median ρ = 0.51 versus 0.40 for SE-selected CpGs. At 5% tumour DNA and 30× depth, median tracking of the composition-adjusted signal was ρ = 0.01.

In the 15 Cohort 2 pairs, seven of eight SEs correlate across patients, yet within-patient plasma–Visium profile concordance has median ρ = −0.024. For the 88 published melanoma plasma profiles versus the pure healthy cfDNA template, median ρ = 0.952 (IQR 0.881–0.976).

Cohort 4 (WashU) included four on-treatment collections (WU1609, WU2130, WU2356 and WU2204) and eight patients shared with Cohort 2. Among the six pre-ICI patients (3 DCB, 3 NDB), SE7, SE8 and reversed SE4 gave AUCs of 0.67, 0.56 and 0.67 (exact P = 0.70, 1.00 and 0.70).

## GitHub & Zenodo Links and Archive Contents

The release addresses are placeholders pending publication.

- GitHub code repository — `https://github.com/<GITHUB_USERNAME>/Liquid-EcoTyper-Reanalysis`
- Zenodo data archive — `https://doi.org/10.5281/zenodo.<ZENODO_RECORD_ID>`

Five Zenodo archives are planned.

- **Simulation A** contains blood-composition mixtures, `LSE_A.tsv`, the design and returned scores.
- **Simulation C** contains tumour dilution mixtures, `LSE_C.tsv`, the design and returned scores.
- **Simulation D** contains depth and donor replicates, `LSE_D.tsv`, the design and returned scores.
- The **extracted matrices archive** contains model-feature methylation matrices for tumour, healthy plasma and sorted-cell inputs.
- **Atlas archive** contains the reference atlas data used to construct cfDNA backgrounds.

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
    manuscript/
    source_data/

## Core Code Correspondence Table

| Script / Module | Role | Corresponding Figures & Source Data |
|---|---|---|
| `code/01_data_preparation/04_map_model_cpg_features.py` (with `07`–`09` checks) | Map and verify the 38,431 model CpGs across GRCh38, HM450, hg19 and atlas index | `model_cpgs.tsv`, `logs/verify_coordinates.log` (Supplementary Methods Sec. 2–3) |
| `code/01_data_preparation/05_extract_tcga_skcm_beta.R`, `06_extract_loyfer_atlas_beta.py` (with `01`–`03` fetchers) | Fetch GSE186458 WGBS atlas and extract 38,431-CpG beta matrices for atlas and TCGA SKCM | `atlas_beta.tsv.gz`, `skcm_model_beta.tsv.gz` (Supplementary Methods Sec. 3) |
| `code/02_simulation_and_web_validation/01_build_simulation_inputs_AC.py` | Build zero-tumour blood-perturbation (Set A) and 40-tumour dilution (Set C) web inputs | `LSE_A.tsv`, `LSE_C.tsv`, `design_A.tsv`, `design_C.tsv` (Fig. 1b,c; Fig. 2; ED Fig. 3a,b) |
| `code/02_simulation_and_web_validation/02_build_depth_simulation_inputs_D.py` | Build three-donor and finite-depth (30×, 10×) dilution inputs (Set D) | `LSE_D.tsv`, `design_D.tsv` (Extended Data Fig. 3c) |
| `code/02_simulation_and_web_validation/03_analyse_web_outputs_AC.py`, `05_compare_22donor_vs_23donor_runs.py` | Summarize web-server runs and compare 22-donor vs 23-donor partial tracking | `run_comparison_C.csv` (Fig. 2a; Supplementary Methods Sec. 5) |
| `code/02_simulation_and_web_validation/04_analyse_depth_outputs_D.py` | Evaluate single-sample vs baseline-adjusted tracking across depths (Set D) | `D_depth_tracking.csv` (Extended Data Fig. 3c) |
| `code/02_simulation_and_web_validation/06_assess_cpg_clustering_noise.py`–`09_assess_signal_to_noise_donors.py` | Quantify read-level CpG clustering, variable coverage and donor-background SNR | `logs/simulation_realism.log` (Supplementary Methods Sec. 4) |
| `code/03_published_cohort_reanalysis/01_analyse_training_purity_coupling.py` | Correlate TCGA SKCM training SE labels with InfiniumPurify tumour purity | `training_labels_vs_purity.csv` (Extended Data Fig. 1d) |
| `code/03_published_cohort_reanalysis/02_analyse_se7_pc1_residual.py` | Evaluate full and leave-one-out PC1 rank residuals of plasma SE7 and SE8 | `se7_residual.csv` (Extended Data Fig. 1c; Supplementary Methods Sec. 1) |
| `code/04_gi_independent_analysis/` (`17_evaluate_gi_tissue_se_prediction.py`, `19_simulate_gi_panel_dilution.py`, `20_simulate_gi_wgbs_dilution.py`, plus steps `01`–`16`, `18`, `21`–`22`) | Independent CpG-level vs 66-score cell-composition validation in 1,096 TCGA GI tumours | `ED2a_tissue.csv`, `ED2b_wgbs_dilution.csv`, `ED2c_panel_dilution.csv` (Extended Data Fig. 2) |
| `code/05_figures/generate_figures_and_source_data.py` | Master script generating all main & Extended Data figures, Cohort 2/4 reanalysis, CSVs and unformatted `Source_Data.xlsx` | **Figs. 1–2**, **Extended Data Figs. 1–4**, `source_data/*.csv`, `Source_Data.xlsx`, `numbers.json` |
