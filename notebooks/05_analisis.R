# 05_analisis.R: composición y diversidad a partir de los archivos de Bracken

library(readr); library(dplyr); library(tidyr); library(ggplot2); library(vegan)
nivel <- "genero"                    # "especie" o "genero"
dir_bracken <- ifelse(nivel == "especie", "results/bracken", "results/bracken_genus")
setwd("~/mini-shotgun")                      # raíz del proyecto
dir.create("results/figures", showWarnings = FALSE)

# 1. Leer los 6 archivos .bracken y unirlos en una tabla larga
files <- list.files(dir_bracken, pattern = "\\.bracken$", full.names = TRUE)
long <- lapply(files, function(f) {
  read_tsv(f, show_col_types = FALSE) |>
    mutate(sample  = sub("_(high|low)_fiber\\.bracken$", "", basename(f)),
           group   = ifelse(grepl("high", basename(f)), "HF", "LF"),
           species = name, reads = new_est_reads) |>
    select(sample, group, species, reads)
}) |> bind_rows()

# 2. Matriz especies x muestras (filas = especies, columnas = muestras)
mat <- long |> select(sample, species, reads) |>
  pivot_wider(names_from = sample, values_from = reads, values_fill = 0)
m <- as.matrix(mat[, -1]); rownames(m) <- mat$species
meta <- distinct(long, sample, group)
meta <- meta[match(colnames(m), meta$sample), ]
print(colSums(m))                            # profundidad por muestra

# 3. Composición: abundancia relativa de las 10 especies más abundantes
rel <- sweep(m, 2, colSums(m), "/")
top <- names(sort(rowMeans(rel), decreasing = TRUE))[1:10]
plot_df <- as.data.frame(rel) |> tibble::rownames_to_column("species") |>
  pivot_longer(-species, names_to = "sample", values_to = "rel") |>
  mutate(species = ifelse(species %in% top, species, "Otras")) |>
  group_by(sample, species) |> summarise(rel = sum(rel), .groups = "drop") |>
  left_join(meta, by = "sample")
p1 <- ggplot(plot_df, aes(sample, rel, fill = species)) + geom_col() +
  facet_wrap(~group, scales = "free_x") + theme_minimal() +
  labs(x = NULL, y = "Abundancia relativa", fill = ifelse(nivel == "especie", "Especie", "Género"))
  ggsave(paste0("results/figures/composicion_", nivel, ".png"), p1, width = 9, height = 5, dpi = 200)

# 4. Diversidad alfa: rarefacer todas las muestras a la profundidad de la más pequeña
set.seed(42)
d_min <- min(colSums(m))
r <- rrarefy(t(m), d_min)                    # filas = muestras
alpha <- data.frame(sample = rownames(r), observadas = specnumber(r),
                    shannon = diversity(r, "shannon")) |> left_join(meta, by = "sample")
print(alpha)
p2 <- ggplot(alpha, aes(group, shannon, color = group)) + geom_point(size = 3) +
  geom_text(aes(label = sample), vjust = -1, show.legend = FALSE) + theme_minimal() +
  labs(x = NULL, y = paste0("Shannon (rarefacción a ", d_min, " lecturas)"))
  p2 <- p2 + expand_limits(y = 2)
  ggsave(paste0("results/figures/alfa_shannon", nivel, ".png"), p1, width = 5, height = 4, dpi = 200)

# 5. Diversidad beta: Bray-Curtis sobre abundancias relativas y PCoA
bc <- vegdist(t(rel), method = "bray")
pcoa <- cmdscale(bc, k = 2, eig = TRUE)
ev <- pcoa$eig; var <- round(100 * ev[1:2] / sum(ev[ev > 0]), 1)
coords <- data.frame(pcoa$points, sample = rownames(pcoa$points)) |> left_join(meta, by = "sample")
p3 <- ggplot(coords, aes(X1, X2, color = group, label = sample)) + geom_point(size = 3) +
  geom_text(vjust = -1, show.legend = FALSE) + theme_minimal() +
  labs(x = paste0("PCo1 (", var[1], "%)"), y = paste0("PCo2 (", var[2], "%)"))
  ggsave(paste0("results/figures/pcoa_bray_", nivel, ".png"), p3, width = 6, height = 5, dpi = 200)

# 6. Registrar versiones de R y paquetes (reproducibilidad)
writeLines(capture.output(sessionInfo()), "docs/sessionInfo.txt")

