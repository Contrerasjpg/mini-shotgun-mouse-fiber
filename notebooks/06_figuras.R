# 06_figuras.R: figura final (genus level)
library(readr); library(dplyr); library(tidyr); library(ggplot2)
library(vegan); library(patchwork); library(ggrepel) 
setwd("~/mini-shotgun")

# --- 1. Datos: tabla género x muestras ---
files <- list.files("results/bracken_genus", pattern = "\\.bracken$", full.names = TRUE)
long <- lapply(files, function(f) {
  read_tsv(f, show_col_types = FALSE) |>
    mutate(sample = sub("_(high|low)_fiber\\.bracken$", "", basename(f)),
           group  = ifelse(grepl("high", basename(f)), "HF", "LF"),
           taxon  = name, reads = new_est_reads) |>
    select(sample, group, taxon, reads)
}) |> bind_rows()
mat <- long |> select(sample, taxon, reads) |>
  pivot_wider(names_from = sample, values_from = reads, values_fill = 0)
m <- as.matrix(mat[, -1]); rownames(m) <- mat$taxon
meta <- distinct(long, sample, group); meta <- meta[match(colnames(m), meta$sample), ]
rel <- sweep(m, 2, colSums(m), "/")
depth <- colSums(m)    # lecturas por muestra, para las etiquetas del panel A
cols_grp <- c(HF = "#E69F00", LF = "#0072B2")        # Okabe-Ito (daltónicos)

# --- 2. Panel A: composición ---
top <- names(sort(rowMeans(rel), decreasing = TRUE))[1:8]
df <- as.data.frame(rel) |> tibble::rownames_to_column("taxon") |>
  pivot_longer(-taxon, names_to = "sample", values_to = "rel") |>
  mutate(taxon = ifelse(taxon %in% top, taxon, "Other")) |>
  group_by(sample, taxon) |> summarise(rel = sum(rel), .groups = "drop") |>
  left_join(meta, by = "sample")
df$taxon  <- factor(df$taxon, levels = c(top, "Other"))
df$sample <- factor(df$sample, levels = meta$sample[order(meta$group, meta$sample)])
pal <- setNames(c("#332288","#CC6677","#DDCC77","#117733","#88CCEE","#882255","#44AA99","#AA4499","#BFBFBF"),
                levels(df$taxon))
pA <- ggplot(df, aes(sample, rel, fill = taxon)) + geom_col(width = 0.8) +
  facet_grid(~ group, scales = "free_x", space = "free_x",
             labeller = as_labeller(c(HF = "High fiber", LF = "Low fiber"))) +
  scale_fill_manual(values = pal,
                    labels = function(x) lapply(x, function(s) if (s == "Other") s else bquote(italic(.(s))))) +
  scale_x_discrete(labels = function(x) paste0(x, "\n", formatC(depth[x], big.mark = ",", format = "d"), " reads")) +
  scale_y_continuous(expand = c(0, 0)) +
  labs(x = NULL, y = "Relative abundance", fill = "Genus") +
  theme_classic(base_size = 11)


# --- 3. Paneles B y C: diversidad alfa (rarefacción a la muestra más pequeña) ---
set.seed(42)
d_min <- min(colSums(m))
r <- rrarefy(t(m), d_min)
alpha <- data.frame(sample = rownames(r), observed = specnumber(r),
                    shannon = diversity(r, "shannon")) |> left_join(meta, by = "sample")
alpha_plot <- function(v, lab) {
  ggplot(alpha, aes(group, .data[[v]], color = group)) + geom_point(size = 3) +
    stat_summary(fun = mean, fun.min = mean, fun.max = mean, geom = "crossbar",
                 width = 0.4, linewidth = 0.3, color = "black") +
    scale_x_discrete(labels = c(HF = "High fiber", LF = "Low fiber")) +
    scale_color_manual(values = cols_grp, guide = "none") +
    labs(x = NULL, y = lab) + theme_classic(base_size = 11)
}
pB <- alpha_plot("shannon", "Shannon index")
pC <- alpha_plot("observed", "Observed genera")

# --- 4. Panel D: PCoA de Bray-Curtis ---
bc <- vegdist(t(rel), method = "bray")
pc <- cmdscale(bc, k = 2, eig = TRUE)
ev <- pc$eig; ve <- round(100 * ev[1:2] / sum(ev[ev > 0]), 1)
co <- data.frame(pc$points, sample = rownames(pc$points)) |> left_join(meta, by = "sample")
pD <- ggplot(co, aes(X1, X2, color = group, label = sample)) + geom_point(size = 3) +
  geom_text_repel(size = 3, box.padding = 0.7, point.padding = 0.5,
                  min.segment.length = 0, seed = 1, show.legend = FALSE)+
  scale_color_manual(values = cols_grp, labels = c(HF = "High fiber", LF = "Low fiber"), name = NULL) +
  scale_x_continuous(expand = expansion(mult = 0.15)) +
  scale_y_continuous(expand = expansion(mult = 0.15)) +
  labs(x = paste0("PCo1 (", ve[1], "%)"), y = paste0("PCo2 (", ve[2], "%)")) +
  theme_classic(base_size = 11)

# --- 5. Unir y guardar ---
cap <- paste0(
  "n = 3 per group (one sample per litter and diet); descriptive only. Horizontal bars in B and C show the mean.\n",
  "Alpha diversity rarefied to ", d_min, " reads. Bray-Curtis PCoA on relative abundances.\n",
  "Kraken2 (Standard-8) + Bracken (genus level, >=10 reads); mouse reads removed (GRCm39).\n",
  "Reads assigned to genus are shown under each sample in A.")
cat(cap)                                  # comprobar que el texto es el esperado

fig <- pA / (pB | pC | pD) +
  plot_layout(heights = c(1.2, 1)) +
  plot_annotation(tag_levels = "A", caption = cap,
                  theme = theme(plot.caption = element_text(hjust = 0, size = 8)))

ggsave("results/figures/Figure1_genus.png", fig, width = 10, height = 8, dpi = 300)
ggsave("results/figures/Figure1_genus.pdf", fig, width = 10, height = 8)

writeLines(capture.output(sessionInfo()), "docs/sessionInfo.txt")
