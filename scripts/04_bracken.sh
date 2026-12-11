#!/bin/bash
set -e
# 04_bracken.sh: reestima abundancias a nivel de especie a partir de los reportes de Kraken2
cd "$(dirname "$0")/.." || exit 1
BRACKEN_PY="$HOME/tools/Bracken/src/est_abundance.py"
KMER="db/kraken2/database150mers.kmer_distrib"
mkdir -p results/bracken

for rep in results/kraken/*.report; do
  s=$(basename "$rep" .report)
  python "$BRACKEN_PY" -i "$rep" \
    -o "results/bracken/${s}.bracken" \
    --out-report "results/bracken/${s}.bracken.report" \
    -k "$KMER" -l S -t 10
done