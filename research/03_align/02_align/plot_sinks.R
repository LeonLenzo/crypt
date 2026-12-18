#!/usr/bin/env Rscript
# Where the reads sit, not how many: every touched gene on two scale-free axes.
#
#   Rscript research/03_align/02_align/plot_sinks.R
#
# Reads  data/sinks_genes.tsv, data/sinks_species.tsv   (from prep_sinks.py)
# Writes sinks.png
#
# Two panels, because the question has two levels. The species panel asks how widely a species'
# reads are spread (a present organism spreads; the host in SRR14239691 holds 44,812 genes).
# The gene panel asks how tightly one gene's reads are stacked. A sink is a gene that is large
# AND tight, and it should sit in a corner with nothing real beside it.
#
# LOG X ON BOTH, because read counts span five orders of magnitude and the whole point is that
# the count is not the discriminator.

suppressPackageStartupMessages({library(ggplot2); library(dplyr); library(readr); library(scales); library(patchwork)})

HERE <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))
if (is.na(HERE) || !nzchar(HERE)) HERE <- "research/03_align/02_align"
DATA <- file.path(HERE, "data")

g <- read_tsv(file.path(DATA, "sinks_genes.tsv"), show_col_types = FALSE)
s <- read_tsv(file.path(DATA, "sinks_species.tsv"), show_col_types = FALSE)

# The host is the positive control for "an organism that is really there", so it is drawn as
# its own class rather than folded in with the fungi.
classify <- function(d) {
  dplyr::mutate(d, class = dplyr::case_when(
    kind == "host" ~ "host",
    called == "yes" ~ "fungus, called",
    TRUE ~ "fungus, not called"))
}
g <- classify(g); s <- classify(s)

pal <- c("host" = "#1b6ca8", "fungus, called" = "#c8532f", "fungus, not called" = "#9aa0a6")

base <- theme_minimal(base_size = 9) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_line(linewidth = 0.2, colour = "grey90"),
        strip.text = element_text(size = 8, hjust = 0),
        legend.position = "bottom", legend.title = element_blank(),
        legend.key.size = unit(7, "pt"))

p1 <- ggplot(s, aes(unique_reads, genes_with_reads, colour = class)) +
  geom_point(size = 0.9, alpha = 0.85) +
  scale_x_log10(labels = label_log()) + scale_y_log10(labels = label_log()) +
  scale_colour_manual(values = pal) +
  facet_wrap(~run, nrow = 1) +
  labs(x = "species-unique reads", y = "genes carrying reads") + base

p2 <- ggplot(g, aes(reads, top_bin_share, colour = class)) +
  geom_point(size = 0.7, alpha = 0.7) +
  scale_x_log10(labels = label_log()) +
  scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1)) +
  scale_colour_manual(values = pal) +
  facet_wrap(~run, nrow = 1) +
  labs(x = "reads on the gene", y = "share in the busiest bin") + base

ggsave(file.path(HERE, "sinks.png"), (p1 / p2) + plot_layout(guides = "collect") &
         theme(legend.position = "bottom"),
       width = 9, height = 5, dpi = 300)
cat("wrote", file.path(HERE, "sinks.png"), "\n")
