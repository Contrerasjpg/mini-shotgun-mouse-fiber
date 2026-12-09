#!/bin/bash
# 02_fastp.sh: recorte de adaptadores y filtrado de calidad

# Ubicarse en la raíz del proyecto sin importar desde dónde se ejecute
cd "$(dirname "$0")/.." || exit 1

# Para cada archivo R1 busca su pareja R2 y procesa el par
for r1 in data/subsampled/*_R1.fastq.gz; do
  # Inferir ruta del R2 correspondiente y extraer el ID limpio de la muestra
  r2="${r1/_R1/_R2}"
  s=$(basename "$r1" _R1.fastq.gz)
  # -i/-I: entrada R1/R2 | -o/-O: salida R1/R2 limpia
  # --detect_adapter_for_pe: detección automática de adaptadores por solapamiento PE
  #--cut_tail --cut_mean_quality 20: ventana deslizante desde 3′ hacia 5′; recorta por el extremo 3′ hasta encontrar una ventana con media ≥ Q20.


  # -q 20: calidad mínima por base (Phred Q20) | -l 50: longitud mínima de lectura (50 pb)
  # -w 4: hilos de CPU | -h/-j: reportes individuales HTML y JSON
  fastp \
    -i "$r1" -I "$r2" \
    -o "data/trimmed/${s}_R1.fastq.gz" -O "data/trimmed/${s}_R2.fastq.gz" \
    --detect_adapter_for_pe \
    --cut_tail --cut_mean_quality 20 \
    -q 20 -l 50 \
    -w 4 \
    -h "results/fastp/${s}.html" -j "results/fastp/${s}.json"
done

# Consolidar métricas de todas las muestras en un reporte único
multiqc results/fastp -o results/fastp --force 