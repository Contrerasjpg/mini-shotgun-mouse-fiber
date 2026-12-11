#!/bin/bash
# 02b_host_removal.sh: elimina lecturas de ratón (GRCm39) antes de Kraken2
cd "$(dirname "$0")/.." || exit 1
mkdir -p data/nohost

for r1 in data/trimmed/*_R1.fastq.gz; do
  r2="${r1/_R1/_R2}"
  s=$(basename "$r1" _R1.fastq.gz)
  minimap2 -ax sr -t 4 db/mouse/GRCm39.mmi "$r1" "$r2" 2> "logs/minimap2_${s}.log" \
    | samtools fastq -n -f 12 -F 256 \
        -1 "data/nohost/${s}_R1.fastq.gz" -2 "data/nohost/${s}_R2.fastq.gz" \
        -0 /dev/null -s /dev/null -
done

#minimap2 -ax sr: alinea las lecturas cortas al genoma y escribe el resultado como SAM, que pasa por la tubería sin guardarse en disco.
#samtools fastq: convierte el alineamiento de nuevo a FASTQ, filtrando por la bandera (flag) de cada lectura.
#-f 12: conserva solo las lecturas con 4 + 8, es decir, "esta lectura no mapeó" y "su pareja tampoco".
#-F 256: descarta alineamientos secundarios, para no contar dos veces.
#-n: no añade /1 ni /2 a los nombres.
#-0 /dev/null -s /dev/null: tira las lecturas sin pareja o ambiguas.