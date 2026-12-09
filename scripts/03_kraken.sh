#!/bin/bash
# 03_kraken.sh: clasificación taxonómica de cada muestra con Kraken2
cd "$(dirname "$0")/.." || exit 1

for r1 in data/trimmed/*_R1.fastq.gz; do
  r2="${r1/_R1/_R2}"                      # el nombre de R2 sale de cambiar R1 por R2
  s=$(basename "$r1" _R1.fastq.gz)        # nombre de la muestra
  kraken2 --db db/kraken2 --paired "$r1" "$r2" \
    --threads 4 --memory-mapping \
    --report "results/kraken/${s}.report" \
    --output /dev/null
done

