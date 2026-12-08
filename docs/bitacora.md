# Bitácora: mini-proyecto shotgun (ratón, dieta alta vs. baja en fibra)

## 0. Entorno
- Por qué: aislar versiones de herramientas por proyecto, nunca instalar en base.
- Lección: instalar por etapas y probar con `--version`.

## 1. Elegir dataset
- Por qué: necesitaba un estudio con grupos explícitos en los metadatos de ENA.
- Lección: descartados Crohn, gato y prematuros por no tener etiquetas claras.

## 2. Descarga y verificación
- Por qué: solo 2 M de pares por muestra para que corra en la Mac.
- Lección: "terminado" en el log no prueba nada; el chequeo real es `seqkit stats`.

## 3. QC (FastQC + MultiQC)
- Script: scripts/01_qc.sh
- Por qué: revisar calidad y adaptadores antes de limpiar.
- Qué vi: (pendiente)
- Lección: (pendiente) 