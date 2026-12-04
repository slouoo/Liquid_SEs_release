#!/usr/bin/env bash
# Original: run_se_select.sh. Role: run se cpg selection pipeline.
# SE CpG selection chain: DMP per cohort -> LOCO selection -> beta extraction.
set -euo pipefail
cd "$(dirname "$0")"
R=~/miniconda3/envs/r46/bin/Rscript
O=~/GWAS/out/MCP/se
$R 13_run_tcga_gi_se_dmp.R > $O/dmp.log 2>&1
python 14_select_loco_se_cpgs.py > $O/loco.log 2>&1
$R 15_extract_tcga_gi_se_cpg_beta.R > $O/extract.log 2>&1
echo "selection chain finished"
