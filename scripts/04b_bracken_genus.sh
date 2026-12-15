#!/bin/bash
set -e
# 04b_bracken_genus.sh: igual que 04_bracken.sh pero a nivel de género (-l G)
cd "$(dirname "$0")/.." || exit 1
BRACKEN_PY="$HOME/tools/Bracken/src/est_abundance.py"
KMER="db/kraken2/database150mers.kmer_distrib"
mkdir -p results/bracken_genus

for rep in results/kraken/*.report; do
  s=$(basename "$rep" .report)
  python "$BRACKEN_PY" -i "$rep" \
    -o "results/bracken_genus/${s}.bracken" \
    --out-report "results/bracken_genus/${s}.bracken.report" \
    -k "$KMER" -l G -t 10
done