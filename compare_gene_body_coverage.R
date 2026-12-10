#!/usr/bin/env Rscript
# Compare global gene body coverage for the configured projects, configured samples.
# Usage: Rscript compare_gene_body_coverage.R [--config FILE]
# Output: comparison_geneBodyCoverage.pdf alongside this script.

args <- commandArgs(trailingOnly = TRUE)
if (!(length(args) == 0 || (length(args) == 2 && args[1] == "--config"))) {
  stop("Usage: Rscript compare_gene_body_coverage.R [--config FILE]")
}
script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (length(script_arg) != 1) stop("Run this script with Rscript.")
script_path <- normalizePath(sub("^--file=", "", script_arg), mustWork = TRUE)
source(file.path(dirname(script_path), "config_utils.R"))
config <- load_config(if (length(args)) args[2], dirname(script_path))

projects <- order_projects(config$projects)
inputs <- setNames(file.path(config$analyses_dir, unname(projects), config$layout$bam_dir,
                             config$files$global_coverage), names(projects))
samples <- names(config$samples)
project_colors <- project_colors_for(names(inputs))
sample_lines <- setNames(seq_along(samples), samples)
bam_names <- sub("\\.bam$", "", gsub("\\{id\\}", "%s", config$files$bam))

read_coverage <- function(path) {
  data <- read.delim(path, check.names = FALSE, stringsAsFactors = FALSE)
  if (!identical(names(data), c("Percentile", as.character(1:100)))) {
    stop("Unexpected percentile columns: ", path)
  }
  expected <- sprintf(bam_names, unname(config$samples))
  if (anyDuplicated(data[[1]]) || !setequal(data[[1]], expected)) {
    stop("Missing, unexpected or duplicate samples: ", path)
  }
  data <- data[match(expected, data[[1]]), -1, drop = FALSE]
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

profiles <- lapply(inputs, read_coverage)
output <- file.path(dirname(script_path), "comparison_geneBodyCoverage.pdf")

pdf(output, width = 11, height = 6, bg = "white")
layout(matrix(c(1, 2), nrow = 1), widths = c(4, 1.6))
par(mar = c(5, 5, 4, 1))
plot(
  1:100, profiles[[1]][1, ], type = "n", xlim = c(1, 100),
  ylim = c(0, 1.05), xaxt = "n",
  xlab = "Gene body position (percentile, 5' -> 3')",
  ylab = "Coverage normalized per sample (min-max)",
  main = "Gene body coverage"
)
axis(1, at = c(1, seq(10, 100, by = 10)))
abline(h = seq(0, 1, by = 0.2), col = "grey90")
for (project in names(profiles)) {
  for (sample in samples) {
    lines(1:100, profiles[[project]][sample, ],
          col = project_colors[project], lty = sample_lines[sample], lwd = 2)
  }
}
par(mar = c(0, 0, 0, 0))
plot.new()
legend("top", legend = names(project_colors), col = project_colors,
       lty = 1, lwd = 2, bty = "n", title = "Project", cex = 0.9)
legend("center", legend = samples, col = "grey25", lty = sample_lines,
       lwd = 2, bty = "n", title = "Sample", cex = 0.9)
dev.off()
cat("Figure created:", output, "\n")
