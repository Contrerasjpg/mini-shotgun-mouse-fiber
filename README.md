# Gut microbiome response to dietary fiber in mice: a shotgun metagenomics mini-project

A small, reproducible shotgun metagenomics workflow (QC → trimming → host removal → taxonomic profiling → diversity analysis) run on a MacBook Pro (M3 Pro, 18 GB RAM) using public data. I built it to practise the full pipeline from the command line.

![Figure 1](results/figures/Figure1_genus.png)

**A** genus-level composition; **B** Shannon index and **C** observed genera (rarefied to 18,452 reads); **D** Bray-Curtis PCoA. n = 3 per group; descriptive only.

## Question
Does a diet high in soluble fiber (inulin + pectin) change the composition of the gut microbiota of conventional C57BL/6J mice compared with a low-fiber diet?

## Data
Public data from ENA project [PRJEB37383](https://www.ebi.ac.uk/ena/browser/view/PRJEB37383) (Illumina HiSeq, 2×150 bp), associated with doi:[10.1038/s41522-022-00313-z](https://doi.org/10.1038/s41522-022-00313-z). Mice came from three litters (A, B, C) and received a high-fiber (HF) or low-fiber (LF) diet for 7 days.

I used one sample per litter and diet (A1, B1, C1 × HF, LF = 6 samples) and only the **first 2 million read pairs** of each, so the analysis fits on a laptop. These are not randomly sampled reads. Sample list: `metadata/selected.tsv`.

## Pipeline

| Step | Tool (version) | Key parameters | Script |
|---|---|---|---|
| Download | curl, gunzip, head | first 8,000,000 lines (2 M pairs) | `scripts/download_one.sh` |
| QC | FastQC 0.13.0, MultiQC 1.35 | | `scripts/01_qc.sh` |
| Trimming | fastp 1.4.0 | `--detect_adapter_for_pe --cut_tail --cut_mean_quality 20 -q 20 -l 50` | `scripts/02_fastp.sh` |
| Host removal | minimap2 2.31, samtools 1.24 | `-ax sr` vs GRCm39 (RefSeq GCF_000001635.27); keep pairs where both mates are unmapped (`-f 12 -F 256`) | `scripts/02b_host_removal.sh` |
| Classification | Kraken2 2.17.2 | Standard-8 database (2026-10-22), `--paired --memory-mapping` | `scripts/03_kraken.sh` |
| Abundance estimation | Bracken (GitHub, commit 8732ef5) | 150-mer distribution, `-l S` and `-l G`, `-t 10` | `scripts/04_bracken.sh`, `scripts/04b_bracken_genus.sh` |
| Analysis & figure | R (vegan, ggplot2, patchwork) | rarefaction, Bray-Curtis PCoA | `notebooks/05_analisis.R`, `notebooks/06_figuras.R` |

## Results (descriptive)
- **Host DNA varied enormously**: roughly 7 % to 96 % of read pairs mapped to mouse, which is why host removal mattered (see below).
- **High fiber**: *Bacteroides* made up about 84–92 % of genus-level assignments, with low Shannon diversity (0.41–0.79).
- **Low fiber**: *Bacteroides* fell to about 38–63 %, *Akkermansia* rose (about 13–47 %), and Shannon was higher (1.43–1.63).
- **Richness did not separate the groups** (observed genera overlap); the difference is in evenness.
- Bray-Curtis PCoA: PCo1 (80.9 %) separates HF (tight cluster) from LF (dispersed).

| Sample | Reads assigned to genus | Approx. % read pairs mapping to mouse |
|---|---|---|
| A1HF | 1,063,151 | 11 |
| B1HF | 437,454 | 36 |
| C1HF | 860,786 | 17 |
| A1LF | 25,932 | 93 |
| B1LF | 718,539 | 7 |
| C1LF | 18,452 | 96 |

## Limitations
- **n = 3 per group**, one sample per litter and diet: results are exploratory, and I did not run significance tests.
- **Very different depths**: A1LF and C1LF have only ~18–26 k genus-assigned reads, so their profiles are less stable. Alpha diversity was rarefied to 18,452 reads.
- **Relative abundances only**: a rise in *Akkermansia* means a larger share, not necessarily more cells.
- **Database coverage**: Standard-8 lacks many mouse-gut bacteria. Part of the dominant *B. thetaiotaomicron* signal at species level may be other Bacteroidales assigned to it; genus level is more robust, but cannot separate native mouse Bacteroidales from *Bacteroides*. 34–80 % of non-host reads stayed unclassified.
- Reads were subsampled from the start of each file, not at random.

## What went wrong along the way (and what I learned)
- **Host reads looked like bacteria.** Before removing mouse reads, the top species in one low-fiber sample was a plant-associated bacterium (*Curtobacterium flaccumfaciens*, ~69,000 pairs) and *Homo sapiens* appeared too. Both vanished after host removal. Kraken2's "Bacteria" fraction is not reliable when the host genome is missing from the database.
- **Trimming parameters matter.** `--cut_right` discarded ~35 % of reads as "too short"; `--cut_tail` kept ~90 %. I compared options on one sample before running all.
- **Silent failures.** Some downloads produced empty files and a Bracken wrapper reported success without creating output. I now check read counts (`seqkit stats`) rather than trusting log messages.
- **Bracken on Apple Silicon**: conda only offered Bracken 1.0.0 for osx-arm64, so I used the GitHub version.

## Reproducing this
```bash
git clone <this repo> && cd mini-shotgun
conda env create -f environment.yml && conda activate mini-shotgun
mkdir -p data/{subsampled,trimmed,nohost} db/{kraken2,mouse} logs results/{qc,fastp,kraken,bracken,bracken_genus,figures}
```
Then: download the 12 files with `xargs -P 5 -L 1 scripts/download_one.sh < metadata/jobs.txt`; fetch the Kraken2 Standard-8 index (2026-10-22) from the [Langmead indexes page](https://benlangmead.github.io/aws-indexes/k2) into `db/kraken2/`; download the GRCm39 genome and build the index with `minimap2 -x sr -d db/mouse/GRCm39.mmi`; clone [Bracken](https://github.com/jenniferlu717/Bracken) to `~/tools/` and check out commit 8732ef5; run the scripts in numerical order. R package versions are in `docs/sessionInfo.txt`. The R scripts assume the project lives in `~/mini-shotgun`.

Raw data and databases are not included (size).

## Repository layout
`scripts/` shell scripts · `notebooks/` R analysis · `metadata/` sample lists · `docs/` lab notebook (`bitacora.md`, in Spanish) and session info · `results/` figures and Bracken tables.