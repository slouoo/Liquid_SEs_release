#!/usr/bin/env bash
# Run per-cohort DMPs, leave-one-cohort-out CpG selection and beta extraction.
set -euo pipefail
code_dir=$(cd "$(dirname "$0")" && pwd)
cd "$code_dir/../.."
out_dir=${GI_SE_DIR:-results/gi/se}
mkdir -p "$out_dir"
"${RSCRIPT:-Rscript}" "$code_dir/13_run_tcga_gi_se_dmp.R" > "$out_dir/dmp.log" 2>&1
"${PYTHON:-python}" "$code_dir/14_select_loco_se_cpgs.py" > "$out_dir/loco.log" 2>&1
"${RSCRIPT:-Rscript}" "$code_dir/15_extract_tcga_gi_se_cpg_beta.R" > "$out_dir/extract.log" 2>&1
echo "selection chain finished"
