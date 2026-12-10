#!/usr/bin/env Rscript
# Compare the two projects for each spliced transcript length class.
# Usage: Rscript plot_gene_body_subsets.R <results_dir> [figures_dir] [--config FILE]
# Inputs: <project>_<class>.geneBodyCoverage.txt
# Outputs: individual and summary figures in PDF and JPEG (300 dpi).

args <- commandArgs(trailingOnly = TRUE)
config_file <- NULL
if (length(args) >= 2 && args[length(args) - 1] == "--config") {
  config_file <- args[length(args)]
  args <- args[seq_len(length(args) - 2)]
}
if (length(args) < 1 || length(args) > 2) {
  stop("Usage: Rscript plot_gene_body_subsets.R <results_dir> [figures_dir] [--config FILE]")
}
script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (length(script_arg) != 1) stop("Run this script with Rscript.")
script_path <- normalizePath(sub("^--file=", "", script_arg), mustWork = TRUE)
source(file.path(dirname(script_path), "config_utils.R"))
config <- load_config(config_file, dirname(script_path))
if (!capabilities("jpeg")) {
  stop("This R installation cannot create JPEG images.")
}
indir <- args[1]
outdir <- if (length(args) == 2) args[2] else indir
if (!dir.exists(outdir) && !dir.create(outdir, recursive = TRUE)) {
  stop("Cannot create figures directory: ", outdir)
}

classes <- c(
  "small" = "Small: < 1,000 bp",
  "medium" = "Medium: 1,000 - 2,499 bp",
  "large" = "Large: 2,500 - 3,499 bp",
  "very_large" = "Very large: >= 3,500 bp"
)
samples <- names(config$samples)
project_colors <- project_colors_for(names(order_projects(config$projects)))
sample_lines <- setNames(seq_along(samples), samples)
# RSeQC row names: BAM file name (with or without extension) built from the [files] bam pattern
bam_names <- sub("\\.bam$", "", gsub("\\{id\\}", "%s", config$files$bam))

read_coverage <- function(path) {
  data <- read.delim(path, check.names = FALSE, stringsAsFactors = FALSE)
  if (!identical(names(data), c("Percentile", as.character(1:100)))) {
    stop("Unexpected percentile columns: ", path)
  }
  ids <- sub("\\.bam$", "", data[[1]])
  expected <- sprintf(bam_names, unname(config$samples))
  if (anyDuplicated(ids) || !setequal(ids, expected)) {
    stop("Missing, unexpected or duplicate samples: ", path)
  }
  data <- data[match(expected, ids), -1, drop = FALSE]
  if (!all(vapply(data, is.numeric, logical(1)))) {
    stop("Non-numeric coverage: ", path)
  }
  values <- as.matrix(data)
  if (any(!is.finite(values)) || any(values < 0)) {
    stop("Missing, non-finite or negative coverage: ", path)
  }
  result <- t(apply(values, 1, function(coverage) {
    limits <- range(coverage)
    if (limits[1] == limits[2]) {
      stop("Cannot normalize constant coverage: ", path)
    }
    (coverage - limits[1]) / (limits[2] - limits[1])
  }))
  rownames(result) <- samples
  result
}

# Read all profiles before creating figures.
profiles <- lapply(names(classes), function(cl) {
  inputs <- setNames(
    file.path(indir, paste0(names(project_colors), "_", cl, ".geneBodyCoverage.txt")),
    names(project_colors)
  )
  lapply(inputs, read_coverage)
})
names(profiles) <- names(classes)

draw_profile <- function(cl, title) {
  plot(
    1:100, profiles[[cl]][[1]][1, ], type = "n", xlim = c(1, 100),
    ylim = c(0, 1.05), xaxt = "n",
    xlab = "Gene body position (percentile, 5' -> 3')",
    ylab = "Coverage normalized per sample (min-max)",
    main = title
  )
  axis(1, at = c(1, seq(10, 100, by = 10)))
  abline(h = seq(0, 1, by = 0.2), col = "grey90")
  for (project in names(project_colors)) {
    for (sample in samples) {
      lines(1:100, profiles[[cl]][[project]][sample, ],
            col = project_colors[project], lty = sample_lines[sample], lwd = 2)
    }
  }
}

open_figure <- function(path, format, width, height) {
  if (format == "pdf") {
    pdf(path, width = width, height = height, bg = "white")
  } else {
    jpeg(path, width = width, height = height, units = "in", res = 300,
         quality = 95, bg = "white")
  }
}

for (format in c("pdf", "jpg")) {
  for (cl in names(classes)) {
    output <- file.path(outdir, paste0("comparison_geneBodyCoverage_", cl, ".", format))
    open_figure(output, format, width = 11, height = 6)
    layout(matrix(c(1, 2), nrow = 1), widths = c(4, 1.6))
    par(mar = c(5, 5, 4, 1))
    draw_profile(cl, paste("Gene body coverage\nSpliced transcripts - ", classes[cl], sep = ""))
    par(mar = c(0, 0, 0, 0))
    plot.new()
    legend("top", legend = names(project_colors), col = project_colors,
           lty = 1, lwd = 2, bty = "n", title = "Project", cex = 0.9)
    legend("center", legend = samples, col = "grey25", lty = sample_lines,
           lwd = 2, bty = "n", title = "Sample", cex = 0.9)
    dev.off()
    cat("Figure created:", output, "\n")
  }

  output <- file.path(outdir, paste0("comparison_geneBodyCoverage_summary.", format))
  open_figure(output, format, width = 14, height = 11)
  layout(matrix(c(1, 2, 3, 4, 5, 5), nrow = 3, byrow = TRUE),
         heights = c(1, 1, 0.16))
  par(oma = c(0, 0, 2, 0), mar = c(4.5, 5, 2.5, 1))
  for (cl in names(classes)) {
    draw_profile(cl, classes[cl])
  }
  mtext("Gene body coverage - spliced transcript lengths",
        outer = TRUE, font = 2, line = 0.5)
  par(mar = c(0, 0, 0, 0))
  plot.new()
  legend("left", legend = names(project_colors), col = project_colors, lty = 1,
         lwd = 2, bty = "n", title = "Project", horiz = TRUE)
  legend("right", legend = samples, col = "grey25", lty = sample_lines,
         lwd = 2, bty = "n", title = "Sample", horiz = TRUE)
  dev.off()
  cat("Figure created:", output, "\n")
}
