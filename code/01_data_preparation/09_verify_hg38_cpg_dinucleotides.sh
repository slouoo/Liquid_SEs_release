#!/usr/bin/env bash
# Original: verify_fasta.sh. Role: verify hg38 cpg dinucleotides.
# Independent check of the hg38 end of the chain: are the model's CpG coordinates really
# CG dinucleotides in GRCh38? Uses a random sample of 3,000 of the 38,431.
set -uo pipefail
cd ~/Liquid_SEs
FA=~/idx/GRCh38/raw/GRCh38.primary_assembly.genome.fa
awk -F'\t' 'NR>1{print $1":"($2+1)"-"$3}' results/02_model_features/model_cpgs.tsv \
  | shuf -n 3000 --random-source=<(yes) > /tmp/lse_regions.txt
samtools faidx -r /tmp/lse_regions.txt "$FA" \
  | awk '/^>/{next} {print toupper($0)}' | sort | uniq -c | sort -rn
echo "--- regions queried: $(wc -l < /tmp/lse_regions.txt)"
