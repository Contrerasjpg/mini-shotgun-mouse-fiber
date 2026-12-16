# Bitácora: mini-proyecto shotgun (ratón, dieta alta vs. baja en fibra)

## 0. Entorno
- Por qué: aislar versiones de herramientas por proyecto, nunca instalar en base.
- Lección: instalar por etapas y probar con `--version`.

## 1. Elegir dataset
- Por qué: necesitaba un estudio con grupos explícitos en los metadatos de ENA.
- Lección: descartados Crohn, gato y prematuros por no tener etiquetas claras. 

## 1b) Errores al elegir el dataset
- Crohn vs controles (ERP017091 / PRJEB15371): descartado. ENA solo decía "Stool sample from China" en todas las muestras, sin grupo. Además el mismo estudio devolvió 122 runs con un acceso y 87 con otro, y el paper habla de 117 muestras. No pude explicar la diferencia.
- Gato (PRJNA758898): sin etiquetas en los nombres y muestras de 90 a 126 M de reads, demasiado pesadas.
- Prematuros (PRJNA630999): 293 runs con códigos aleatorios y sin etiquetas.
- Elegido: PRJEB37383, ratón con dieta alta (HF) o baja (LF) en fibra soluble, con sufijos HF/LF en el nombre. Paper: doi 10.1038/s41522-022-00313-z.
- Diseño: 3 camadas (A, B, C), 2 ratones por dieta y camada. Tomé una muestra por camada y dieta (A1, B1, C1). El "1" probablemente es el ratón dentro de la camada, pero el paper no lo dice.
- Lección: mirar los metadatos de ENA (con `fields=all`) antes de descargar. Sin etiquetas explícitas no hay comparación válida.


## 2. Descarga y verificación
- Por qué: solo 2 M de pares por muestra para que corra en la Mac.
- Lección: "terminado" en el log no prueba nada; el chequeo real es `seqkit stats`. 

## 2b) Errores en la descarga
- Primer intento: el comando tenía un comentario con `#` y zsh, en modo interactivo, no lo trata como comentario. La variable N quedó vacía, `head -n 0` no copió nada y salieron archivos vacíos, sin ningún error visible.
- Después, varios archivos quedaron en 20 bytes (un gzip vacío) aunque el log decía "terminado": usaba `curl -s`, que oculta errores. Solución: `curl -sS` con log de errores por archivo.
- El aviso `curl: (23) Failure writing output` al final es normal: `head` corta la descarga a propósito.
- Una descarga cortada no se puede reanudar si pasa por una tubería (`curl | gunzip | head | gzip`); hay que repetirla.
- Lección: "terminado" no prueba nada. La verificación real es `seqkit stats`: 2,000,000 reads exactos en cada archivo.


## 3. QC (FastQC + MultiQC)
- - Script: `scripts/01_qc.sh`
- Por qué: ver calidad, adaptadores y GC antes de limpiar.
- Parámetros: `-t 4` (hilos), `--outdir` (carpeta de salida).
- Error: mi versión de FastQC no aceptaba `-o`, solo `--outdir`. Ante un error de argumentos conviene revisar `fastqc -h`.
- Qué vi: calidad alta casi todo el largo, adaptadores <1 %, duplicación baja. Contenido por base en rojo en los R1 (sesgo típico de los primeros pb en shotgun). GC distinto en A1LF y C1LF (pico ~36 a 37 %). (Contrastar con el HTML.)
- Lección: las alertas de FastQC se interpretan según el tipo de dato; en metagenomas el GC siempre sale raro. Pregunta abierta: ¿el GC de A1LF y C1LF es composición real? Se revisa con Kraken2.

## 4. Limpieza con fastp
- Script: `scripts/02_fastp.sh`
- Por qué estos parámetros: `--detect_adapter_for_pe` (detecta adaptadores en paired-end), `--cut_tail --cut_mean_quality 20` (recorta colas de baja calidad), `-q 20` (base buena = Q20 o más), `-l 50` (descarta lecturas cortas ambiguas), `-w 4` (hilos).
- Error: con `--cut_right` solo pasó el 64 % de los reads (35 % "too short"). `--cut_right` corta todo lo que queda a la derecha de la primera ventana mala. Lo probé en A1HF con tres variantes: sin recorte 88 %, `--cut_tail` 90 %, `--cut_right` 64 %.
- Segundo susto: tras corregir el script, la gráfica de MultiQC seguía mostrando 64 %. El JSON de fastp confirmó que sí se usó `--cut_tail`; el reporte mostrado era el viejo. Se regenera con `multiqc ... --force`.
- Resultado: ~90 % de los reads pasa en las 6 muestras. Del resto, ~10 % cae por `-q 20`; casi nada por longitud.
- Lección: probar los parámetros con una muestra antes de correr todas, y si un resultado no cambia, revisar el comando guardado en el JSON y la fecha de los archivos antes de culpar a la herramienta.

 # Con este comando verifique el culpable de las lecturas:
 ```bash
mini-shotgun on  main [!+?] via 🅒 mini-shotgun
❯ cd ~/mini-shotgun
R1=data/subsampled/A1HF_high_fiber_R1.fastq.gz
R2=data/subsampled/A1HF_high_fiber_R2.fastq.gz

echo "A) sin recorte por ventana"
fastp -i $R1 -I $R2 --detect_adapter_for_pe -q 20 -l 50 -w 4 -j /tmp/a.json -h /tmp/a.html 2>&1 | grep -E "passed filter|too short"

echo "B) --cut_tail"
fastp -i $R1 -I $R2 --detect_adapter_for_pe --cut_tail --cut_mean_quality 20 -q 20 -l 50 -w 4 -j /tmp/b.json -h /tmp/b.html 2>&1 | grep -E "passed filter|too short"

echo "C) --cut_right (el que corriste)"
fastp -i $R1 -I $R2 --detect_adapter_for_pe --cut_right --cut_mean_quality 20 -q 20 -l 50 -w 4 -j /tmp/c.json -h /tmp/c.html 2>&1 | grep -E "passed filter|too short"
```

Output:
A) sin recorte por ventana
reads passed filter: 3536754
reads failed due to too short: 3646
B) --cut_tail
reads passed filter: 3601324
reads failed due to too short: 5560
C) --cut_right (el que corriste)
reads passed filter: 2559316
reads failed due to too short: 1418462
(mini-shotgun)
mini-shotgun on  main [!+?] via 🅒 mini-shotgun took 1m45s

## 5. Base de datos de Kraken2
- Por qué: Kraken2 asigna taxones comparando k-mers contra una referencia; el tamaño de la base limita la RAM necesaria.
- Elegida: Standard-8 (k2_standard_08_GB_20261022): archaea, bacteria, virus, plásmidos y humano, con tope de 8 GB. Menos sensible que Standard completa, pero cabe en 18 GB.
- Verificado: hash.k2d, opts.k2d, taxo.k2d y database150mers.kmer_distrib (Bracken lo necesita para lecturas de 150 pb).
- Descarga con `curl -C -` para poder reanudar. Borré el .tar.gz tras extraer.
- Limitación: no incluye genoma de ratón.
# Con este comando descargué el clasificador taxonomico:
```bash
cd ~/mini-shotgun
mkdir -p db/kraken2
curl -L -C - -o db/k2_standard_08.tar.gz "https://genome-idx.s3.amazonaws.com/kraken/k2_standard_08_GB_20261022.tar.gz" 
```
# Ya vimos con fastp que conviene probar una muestra antes de correr todas. Con Kraken2, además, nos dirá qué fracción se clasifica:
```bash
cd ~/mini-shotgun
kraken2 --db db/kraken2 --paired \
  data/trimmed/A1HF_high_fiber_R1.fastq.gz data/trimmed/A1HF_high_fiber_R2.fastq.gz \
  --threads 4 --memory-mapping \
  --report /tmp/test.report --output /dev/null
```
# Qué hace cada parte:

# --db db/kraken2: la base que descargaste.
# --paired con R1 y R2: Kraken2 usa la información de ambos extremos del fragmento y los cuenta como un solo par.
# --threads 4: hilos de CPU.
# --memory-mapping: mapea la base en memoria en lugar de cargarla entera cada vez. Los 7.5 GB quedan en la caché del sistema y las siguientes corridas arrancan más rápido.
# --report: la tabla por taxón, que es lo que usaremos después. La dejo en /tmp porque es una prueba.
# --output /dev/null: descarta la clasificación read por read (cientos de MB por muestra). Nosotros solo necesitamos el reporte. 

## 6. Clasificación con Kraken2
- Script: `scripts/03_kraken.sh`
- Parámetros: `--paired` (cuenta R1 y R2 como un solo par), `--memory-mapping` (no carga toda la base en RAM), `--report` (tabla por taxón), `--output /dev/null` (descarta la clasificación read por read).
- Prueba con A1HF: 61.2 % clasificado. *B. thetaiotaomicron* concentraba 44.6 % de los reads.
- Hipótesis equivocada: pensé que serían ratones con microbiota definida. El paper dice que son convencionales; el enriquecimiento de *Bacteroides* en HF concuerda con él.
- Resultado en las 6 muestras (% clasificado): A1HF 61.2, B1HF 28.7, C1HF 50.8, A1LF 8.6, B1LF 41.5, C1LF 7.7.
- Problema: A1LF y C1LF dejan ~92 % sin clasificar, y son las que fallaron el GC en FastQC. No se separa limpio por dieta (B1LF clasifica más que B1HF).
- Hipótesis (sin comprobar): gran parte es ADN del ratón. Se prueba mapeando contra GRCm39.
- Lección: el porcentaje clasificado es un control de calidad en sí mismo; si varía mucho entre muestras, hay que explicarlo antes de comparar abundancias.


## 6b. Comprobar si el sin clasificar era ratón
- Por qué: Kraken2 dejaba 8 a 92 % sin clasificar según la muestra y las dos con más (A1LF y C1LF) eran las del GC raro en FastQC. Standard-8 no incluye ratón.
- Prueba: mapear 200,000 pares de A1LF y A1HF contra el genoma de referencia GRCm39 (RefSeq GCF_000001635.27) con minimap2 (`-x sr`, preset para lecturas cortas).

```bash
conda install -c conda-forge -c bioconda minimap2 samtools
mkdir -p db/mouse
U=https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/635/GCF_000001635.27_GRCm39/GCF_000001635.27_GRCm39_genomic.fna.gz
curl -L -C - -o db/mouse/GRCm39.fna.gz "$U"
minimap2 -x sr -d db/mouse/GRCm39.mmi db/mouse/GRCm39.fna.gz
```

- Resultado: A1LF 92.2 % de lecturas mapean al ratón; A1HF 9.9 %.
- Lección: un sin clasificar alto puede ser el huésped. Medirlo antes de interpretar.
- Hallazgo secundario: A1HF tenía 38.8 % sin clasificar pero solo ~10 % ratón, así que ~29 % no es ratón ni está en Standard-8 (posibles bacterias no presentes en RefSeq; el paper usó una base personalizada).

## 6c. Eliminación del huésped
- Script: `scripts/02b_host_removal.sh`
- Cómo: `minimap2 -ax sr` alinea al genoma; `samtools fastq -f 12 -F 256` conserva solo los pares donde ni R1 ni R2 mapean (criterio conservador). Tarda ~12 min en las 6 muestras.
- Resultado (pares conservados): A1HF 89 %, B1HF 64 %, C1HF 83 %, A1LF 7 %, B1LF 93 %, C1LF 4 %.
- Consecuencia: A1LF y C1LF quedan con 130,868 y 76,798 pares. Habrá que igualar profundidad para comparar diversidad y declarar la limitación.

## 6d. Kraken2 tras quitar el huésped
- % clasificado: A1HF 66, B1HF 38, C1HF 58, A1LF 20, B1LF 43, C1LF 25.
- Hallazgo: en A1LF, los pares asignados a Bacteria cayeron de 125,824 a 26,453 y Eukaryota de 28,582 a 206. Con ratón, la especie principal era *Curtobacterium flaccumfaciens* (69,006 pares, bacteria de plantas); sin ratón desaparece. Eran lecturas de ratón asignadas a una bacteria por Kraken2 (falsos positivos). *Homo sapiens* (28,582 → 206) también era ratón.
- Los taxones plausibles de intestino se mantienen con una pérdida de ~10 a 15 % (precio del criterio conservador).
- Lección: cuando falta el genoma del huésped en la base, un alto porcentaje de "Bacteria" no garantiza que sean bacterias reales. Quitar el huésped antes de clasificar.
- Limitación: el sin clasificar sigue siendo alto (34 a 80 %); hipótesis sin comprobar: bacterias de ratón ausentes de RefSeq.

## Pendiente
- Bracken, análisis en R (rarefacción por la profundidad desigual), `environment.yml` y README.

## 7. Bracken
- Scripts: `scripts/04_bracken.sh`
- Por qué: Kraken2 deja lecturas en rangos altos; Bracken las redistribuye a nivel de especie usando la distribución de k-mers de la base (`database150mers.kmer_distrib`).
- Parámetros: `-l S` (nivel especie), `-t 10` (mínimo 10 lecturas por especie), `-k` archivo de 150 pb.
- Problema 1: `conda install bracken` en Mac M3 (osx-arm64) instaló Bracken 1.0.0 y Kraken 1; `conda search` mostró que solo existe esa versión para la plataforma.
- Solución 1: instalar desde GitHub (~/tools/Bracken, versión/commit: commit 8732ef5 (16 mar 2026)).
- Problema 2: el envoltorio `bracken` imprimía "Bracken complete." pero no creaba archivos. Sospecha (no verificada): rutas relativas.
- Solución 2: llamar directamente a `src/est_abundance.py`.
- Comprobación: en A1HF, 879,628 + 181,789 + 1,897 + 1,242 = 1,064,556 = lecturas clasificadas por Kraken2.
- Resultado preliminar: A1HF 88.6 % *B. thetaiotaomicron* (*Bacteroides* ~91 %); A1LF 62 %, con *Akkermansia* 13 % (frente a 4 % en HF). Coherente con el paper (n = 1 por grupo).
- Cautela: el 88 % de una especie podría reflejar bacterias de ratón sin referencia en RefSeq asignadas a *B. theta*. Interpretar mejor a nivel de género.
- Lecciones: "complete" no prueba éxito, comprobar que existan los archivos; `set -e` en los scripts; tras instalar con conda, revisar `conda list`.

## 8. Análisis en R (composición, alfa y beta)
- Script: `notebooks/05_analisis.R` (readr, dplyr, tidyr, ggplot2, vegan). Versiones en `docs/sessionInfo.txt`.
- Por qué rarefacción: las muestras tienen entre 18,070 y 1,061,345 lecturas asignadas a especie; para comparar diversidad hay que igualar la profundidad (18,070, la de C1LF).
- Resultados (descriptivos, n = 3 por grupo):
  - HF: *B. thetaiotaomicron* ~85-90 %, Shannon ~0.55-0.93.
  - LF: más variable (*B. theta* ~36-62 %, *Akkermansia* 13-48 %), Shannon ~1.5-1.75.
  - PCoA (Bray-Curtis): PCo1 = 80 %, separa HF (agrupadas) de LF (dispersas).
- Concuerda con el paper (enriquecimiento de *Bacteroides* en HF).
- Limitaciones: n = 3, un ratón por camada y dieta, datos composicionales, muy poca profundidad en A1LF y C1LF, posible sesgo de asignación a *B. theta* por falta de referencias de microbiota de ratón en RefSeq.
- Lección: antes de interpretar diversidad, igualar profundidad; y presentar resultados exploratorios como tales.

## 9. Comprobación a nivel de género
- Script: `scripts/04b_bracken_genus.sh` (Bracken con `-l G`) y `notebooks/05_analisis.R` con `nivel <- "genero"`.
- Por qué: ver si el patrón de especie dependía de la resolución a especie (posible sesgo hacia *B. thetaiotaomicron* por falta de referencias de ratón).
- Resultado: el patrón se mantiene. PCoA: PCo1 = 80.9 %. *Bacteroides* ~84-92 % en HF y ~38-63 % en LF. Shannon (rarefacción a 18,452): HF 0.41-0.79, LF 1.43-1.63.
- Matiz: la riqueza (géneros observados) no separa los grupos (HF 61-105, LF 30-131); la diferencia está en la uniformidad.
- Límite de la comprobación: no detecta Bacteroidales de ratón asignados a *Bacteroides*.
- Lección: separar riqueza y uniformidad al hablar de "diversidad"; y recordar que cada comprobación descarta solo una explicación.