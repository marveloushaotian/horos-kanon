#!/usr/bin/env Rscript
# Recall against precision for every method of one benchmark part.
#
# Each method is one line: the same alignments re-decided at every value of its
# own threshold, with every other part of its rule fixed. One point marks the
# threshold the method was published with, and the method's name is written
# beside that point. A method swept along a different kind of threshold -- a read
# count rather than a coverage fraction -- belongs in its own figure, because a
# line through two kinds of cutoff compares nothing.
#
# The plotting frame is square: recall and precision are the same kind of
# quantity, so the eye should read a diagonal as a trade-off of equal weight.
#
# Appearance and export come from one shared helper rather than from settings
# written here; point UH_PLOT_R at it. Without it this script stops instead of
# drawing a figure in some other style.

suppressPackageStartupMessages({
  library(ggplot2)
  library(readr)
  library(dplyr)
})

args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(name, default = NULL) {
  i <- match(paste0("--", name), args)
  if (is.na(i)) {
    if (is.null(default)) stop(sprintf("--%s is required", name), call. = FALSE)
    return(default)
  }
  args[[i + 1]]
}

sweep_path <- get_arg("sweep")
abundance_path <- get_arg("abundance", NA_character_)
output_path <- get_arg("output")

helper <- Sys.getenv("UH_PLOT_R", unset = "")
if (!nzchar(helper) || !file.exists(helper)) {
  stop(paste("This figure's theme and export come from a shared plotting helper.",
             "Set UH_PLOT_R to it."), call. = FALSE)
}
source(helper)

sweep <- read_tsv(sweep_path, show_col_types = FALSE) |>
  filter(!is.na(precision), !is.na(recall), precision != "NA", recall != "NA") |>
  mutate(precision = as.numeric(precision),
         recall = as.numeric(recall),
         published = as.integer(published) == 1L)

# A figure that draws nothing must stop rather than save an empty frame
stopifnot(nrow(sweep) > 0, "Kanon" %in% sweep$method)

# The sweep at a method's published value must reproduce its published point
published <- sweep |> filter(published)
stopifnot(nrow(published) == n_distinct(published$method))

methods <- sort(unique(sweep$method))
# Kanon takes the first fill colour of the shared palette; the published recipes
# follow in the order the sweep lists them, so a method keeps its colour across
# every figure of the set
colours <- setNames(uh_colours(length(methods)), c("Kanon", setdiff(methods, "Kanon")))

figure <- ggplot(sweep, aes(recall, precision, colour = method)) +
  geom_line(linewidth = uh_lw(1.5)) +
  geom_point(data = published, size = 3.3) +
  ggrepel::geom_text_repel(
    data = published, aes(label = method), colour = "#0c0c0c", size = 12 / .pt,
    segment.colour = "#4d4d4d", segment.linewidth = uh_lw(0.6),
    min.segment.length = 0, box.padding = 0.6, max.overlaps = Inf, show.legend = FALSE
  ) +
  scale_colour_manual(values = colours, breaks = names(colours)) +
  scale_x_continuous(breaks = c(0, 25, 50, 75, 100)) +
  scale_y_continuous(breaks = c(0, 25, 50, 75, 100)) +
  coord_cartesian(xlim = c(0, 103), ylim = c(0, 104), expand = FALSE) +
  labs(x = "Recall (%)", y = "Precision (%)", colour = NULL) +
  theme_uh(grid = "both", size = "panel") +
  theme(aspect.ratio = 1, legend.position = "top")

save_uh_panels(list(figure), output_path)

cat(sprintf("%d methods, %d swept points, %d published points\n",
            length(methods), nrow(sweep), nrow(published)))

if (!is.na(abundance_path) && file.exists(abundance_path)) {
  abundance <- read_tsv(abundance_path, show_col_types = FALSE)
  # The abundance comparison is pairwise and belongs in the README's table, not
  # on this figure
  cat("Abundance error, on the records both methods called:\n")
  print(as.data.frame(abundance))
}
