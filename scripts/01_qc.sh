#!/bin/sh
# 01_qc.sh: Control de calidad de las lecturas crudas

# Ir a la raíz del proyecto para que las rutas funcionen desde cualquier carpeta
cd "$(dirname "$0")/.." || exit 1

# FastQC: un reporte por archivo FASTQ
# -t 4 = 4 hilos; --outdir = carpeta de salida; el * incluye los 12 archivos
fastqc -t 4 --outdir results/qc data/subsampled/*.fastq.gz

# MultiQC: junta los 12 reportes en uno (lee y escribe en results/qc)
multiqc results/qc -o results/qc 4