#!/usr/bin/env Rscript
# Every sink gene as its own depth chart, drawn exactly like the spurious/real pair.
#
#   Rscript research/03_align/02_align/plot_sink_grid.R [RUN]
#
# Reads  data/profile_<species>_<gene>_<run>.tsv   (gene_profile.py, non-host genes)
# Writes sink_grid_<run>.png
#
# FREE Y PER PANEL, because these genes span 14,000 to 110,000 reads and a shared axis would
# flatten the smaller ones into the floor; the question here is the SHAPE of each pile, and
# each panel's own peak is the right reference for that. The x axis is real bp in every panel,
# so the widths are comparable even where the heights are not.
#
# The grey line is depth over ALL reads touching the transcript, against the filled area of
# species-unique reads only. Where the two diverge, the uniqueness filter is doing the work;
# where they coincide, every read on that sequence belongs to this species and nowhere else.

suppressPackageStartupMessages({library(ggplot2); library(dplyr); library(scales)})

args <- commandArgs(TRUE)
RUN <- if (length(args)) args[1] else "SRR14239691"
HERE <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))
if (is.na(HERE) || !nzchar(HERE)) HERE <- "research/03_align/02_align"
DATA <- file.path(HERE, "data")
rd <- function(f) read.delim(f, sep = "\t", quote = "", check.names = FALSE)

files <- list.files(DATA, pattern = paste0("^profile_.*_", RUN, "\\.tsv$"), full.names = TRUE)
files <- files[!grepl("profile_triticum_aestivum_", basename(files))]
d <- bind_rows(lapply(files, function(f) {
  x <- rd(f)
  if (!all(c("species", "gene", "position", "depth") %in% names(x))) return(NULL)
  if (!"depth_all" %in% names(x)) x$depth_all <- NA_integer_
  x |> group_by(species, gene, position) |>
    summarise(depth = max(depth), depth_all = max(depth_all), .groups = "drop")
}))

lab <- d |> group_by(species, gene) |> summarise(n = max(position), .groups = "drop") |>
  mutate(panel = sprintf("%s   %s   %d bp", sub("_.*", "", species), gene, n))
d <- left_join(d, lab, by = c("species", "gene")) |>
  mutate(panel = factor(panel, levels = lab$panel[order(-lab$n)]))

ggsave(file.path(HERE, paste0("sink_grid_", RUN, ".png")),
  ggplot(d, aes(position)) +
    geom_area(aes(y = depth), fill = "#c8532f", alpha = 0.25) +
    geom_line(aes(y = depth_all), colour = "grey55", linewidth = 0.3, na.rm = TRUE) +
    geom_line(aes(y = depth), colour = "#c8532f", linewidth = 0.4) +
    scale_y_continuous(labels = label_number(scale_cut = cut_short_scale()),
                       expand = expansion(mult = c(0, 0.05))) +
    scale_x_continuous(expand = expansion(mult = c(0.01, 0.01))) +
    facet_wrap(~panel, scales = "free", ncol = 2) +
    labs(x = NULL, y = NULL) +
    theme_minimal(base_size = 9) +
    theme(panel.grid.minor = element_blank(),
          panel.grid.major = element_line(linewidth = 0.2, colour = "grey90"),
          strip.text = element_text(size = 8, hjust = 0)),
  width = 8, height = 1.5 * ceiling(nrow(lab) / 2) + 0.3, dpi = 300)
cat("wrote", file.path(HERE, paste0("sink_grid_", RUN, ".png")), "\n")
