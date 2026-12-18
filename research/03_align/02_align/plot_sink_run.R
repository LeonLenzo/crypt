#!/usr/bin/env Rscript
# One run, three views of the same fact: a read count says nothing, the shape says everything.
#
#   Rscript research/03_align/02_align/plot_sink_run.R [RUN]
#
# Reads  data/census_species_<run>.tsv, data/census_genes_<run>.tsv, data/profile_*_<run>.tsv
# Writes sinks_<run>.png
#
#   a  how widely a species' reads are spread. An organism that is present spreads; in
#      SRR14239691 the host holds 44,812 genes and 86 of 96 fungal species hold five or fewer.
#   b  how tightly one gene's reads stack, as the share starting in the busiest of 32 bins.
#   c  THE PEAKS THEMSELVES: depth along each profiled transcript, position scaled to its own
#      length and depth to its own maximum, so a 246 bp host gene and a 660 bp sink overlay.
#      The host's busiest genes are drawn as the control, because they are the one set of
#      piles in this library that is certainly real.
#
# The default run is the uninoculated plant, which is the case the module has to get right:
# it is rung 4 of a PUBLISHED panel captioned "an uninoculated plant carries no fungus at all".

suppressPackageStartupMessages({library(ggplot2); library(dplyr); library(readr); library(scales); library(patchwork)})

args <- commandArgs(TRUE)
RUN <- if (length(args)) args[1] else "SRR14239691"
HERE <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))
if (is.na(HERE) || !nzchar(HERE)) HERE <- "research/03_align/02_align"
DATA <- file.path(HERE, "data")
HOST <- "triticum_aestivum"

sp <- read_tsv(file.path(DATA, paste0("census_species_", RUN, ".tsv")), show_col_types = FALSE) |>
  mutate(class = ifelse(species == HOST, "host", "fungus"))
gn <- read_tsv(file.path(DATA, paste0("census_genes_", RUN, ".tsv")), show_col_types = FALSE) |>
  mutate(class = ifelse(species == HOST, "host", "fungus"))

pal <- c(host = "#1b6ca8", fungus = "#c8532f")
base <- theme_minimal(base_size = 9) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_line(linewidth = 0.2, colour = "grey90"),
        legend.position = "none",
        plot.title = element_text(size = 9, face = "plain", hjust = 0))

# ── a. breadth ──────────────────────────────────────────────────────────────────────────────
lab <- sp |> filter(species == HOST | genes_with_reads >= 20)
a <- ggplot(sp, aes(unique_reads, genes_with_reads, colour = class)) +
  geom_point(size = 1.2, alpha = 0.8) +
  ggrepel::geom_text_repel(data = lab, aes(label = species), size = 2.4, seed = 1,
                           min.segment.length = 0, segment.size = 0.2, max.overlaps = 20) +
  scale_x_log10(labels = label_log()) + scale_y_log10(labels = label_log()) +
  scale_colour_manual(values = pal) +
  labs(title = "a   genes carrying reads", x = "species-unique reads", y = NULL) + base

# ── b. concentration ────────────────────────────────────────────────────────────────────────
b <- ggplot(gn, aes(reads, top_bin_share, colour = class)) +
  geom_point(size = 0.8, alpha = 0.6) +
  scale_x_log10(labels = label_log()) +
  scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1)) +
  scale_colour_manual(values = pal) +
  labs(title = "b   share of reads in the busiest bin", x = "reads on the gene", y = NULL) + base

# ── c. the peaks ────────────────────────────────────────────────────────────────────────────
files <- list.files(DATA, pattern = paste0("^profile_.*_", RUN, "\\.tsv$"), full.names = TRUE)
prof <- bind_rows(lapply(files, function(f) {
  d <- suppressWarnings(read_tsv(f, show_col_types = FALSE))
  if (!all(c("species", "gene", "position", "depth") %in% names(d))) return(NULL)
  d
}))
prof <- prof |>
  group_by(species, gene) |>
  mutate(class = ifelse(species == HOST, "host", "fungus"),
         x = position / max(position), y = depth / max(depth),
         total = sum(depth)) |>
  ungroup()
# The busiest six of each class, so neither side is drawn as a thicket.
keep <- prof |> distinct(species, gene, class, total) |> group_by(class) |>
  slice_max(total, n = 6) |> ungroup() |> select(species, gene)
prof <- semi_join(prof, keep, by = c("species", "gene"))

c3 <- ggplot(prof, aes(x, y, group = interaction(species, gene), colour = class)) +
  geom_line(linewidth = 0.35, alpha = 0.85) +
  scale_colour_manual(values = pal) +
  scale_y_continuous(breaks = c(0, 1)) +
  scale_x_continuous(breaks = c(0, 1), labels = c("5'", "3'")) +
  facet_wrap(~class, ncol = 2) +
  labs(title = "c   depth along the transcript, each scaled to its own peak",
       x = NULL, y = NULL) +
  base + theme(strip.text = element_text(size = 8, hjust = 0))

ggsave(file.path(HERE, paste0("sinks_", RUN, ".png")),
       (a | b) / c3 + plot_layout(heights = c(1, 0.9)),
       width = 9, height = 6, dpi = 300)
cat("wrote", file.path(HERE, paste0("sinks_", RUN, ".png")), "\n")
