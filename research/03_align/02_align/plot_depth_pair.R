#!/usr/bin/env Rscript
# Two depth charts: a spurious call and a real one, drawn the same way.
#
#   Rscript research/03_align/02_align/plot_depth_pair.R [RUN]
#
# Reads  data/profile_<species>_<gene>_<run>.tsv   (from gene_profile.py)
# Writes depth_pair_<run>.png
#
# Both genes come from SRR14239691, the uninoculated plant, and they are matched on the two
# things that would otherwise explain a difference: 660 bp against 684, and 110,583 reads
# against 131,850. What is left is the shape.
#
# NATURAL Y, SHARED BETWEEN THE PANELS. A log axis was tried first and rejected: it lifts the
# sink's 10-to-100-read background into visual parity with its own 110,000-read peak, which
# flatters the artefact. On a linear axis the sink is what it is, a single spike over bare
# sequence, and the host is a transcript covered end to end. The shared limit is what makes
# the two readable against each other rather than each against itself.

suppressPackageStartupMessages({library(ggplot2); library(dplyr); library(scales); library(patchwork)})

args <- commandArgs(TRUE)
RUN <- if (length(args)) args[1] else "SRR14239691"
HERE <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))
if (is.na(HERE) || !nzchar(HERE)) HERE <- "research/03_align/02_align"
DATA <- file.path(HERE, "data")
rd <- function(f) read.delim(f, sep = "\t", quote = "", check.names = FALSE)

SPURIOUS <- c("puccinia_graminis", "PGT21_000609")
REAL     <- c("triticum_aestivum", "TraesCS6D03G0168500")

load_one <- function(sp, gene) {
  f <- file.path(DATA, sprintf("profile_%s_%s_%s.tsv", sp, gene, RUN))
  d <- rd(f)
  d |> group_by(position) |> summarise(depth = max(depth), .groups = "drop") |>
    mutate(species = sp, gene = gene)
}

sk <- load_one(SPURIOUS[1], SPURIOUS[2])
hs <- load_one(REAL[1], REAL[2])

ymax <- max(sk$depth, hs$depth)

panel <- function(d, title, colour) {
  ggplot(d, aes(position, depth)) +
    geom_area(fill = colour, alpha = 0.25) +
    geom_line(colour = colour, linewidth = 0.4) +
    scale_y_continuous(limits = c(0, ymax), labels = label_number(scale_cut = cut_short_scale()),
                       expand = expansion(mult = c(0, 0.02))) +
    scale_x_continuous(expand = expansion(mult = c(0.01, 0.01))) +
    labs(title = title, x = NULL, y = NULL) +
    theme_minimal(base_size = 9) +
    theme(panel.grid.minor = element_blank(),
          panel.grid.major = element_line(linewidth = 0.2, colour = "grey90"),
          plot.title = element_text(size = 9, hjust = 0))
}

# Read counts come from the census, never from total depth divided by an assumed read
# length: that estimate would be presented as a count and quietly carry the assumption.
cen <- rd(file.path(DATA, paste0("census_genes_", RUN, ".tsv")))
nreads <- function(sp, gene) {
  v <- cen$reads[cen$species == sp & cen$gene == gene]
  if (length(v)) format(max(v), big.mark = ",") else "?"
}
a <- panel(sk, sprintf("spurious   %s   %d bp   %s reads", SPURIOUS[2], nrow(sk),
                       nreads(SPURIOUS[1], SPURIOUS[2])), "#c8532f")
b <- panel(hs, sprintf("real   %s   %d bp   %s reads", REAL[2], nrow(hs),
                       nreads(REAL[1], REAL[2])), "#1b6ca8")

ggsave(file.path(HERE, paste0("depth_pair_", RUN, ".png")),
       (a | b) & theme(plot.margin = margin(6, 10, 2, 6)),
       width = 8, height = 2.8, dpi = 300)
cat("wrote", file.path(HERE, paste0("depth_pair_", RUN, ".png")), "\n")
