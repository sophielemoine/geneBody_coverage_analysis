# Shared configuration reader for the R scripts. Same file and search order as cdna_config.py:
# --config FILE, $CDNA_CONFIG, ./config.ini, then config.ini next to the scripts.
# $CDNA_ANALYSES_DIR overrides [paths] analyses_dir.

read_ini <- function(path) {
  sections <- list()
  section <- ""
  for (line in readLines(path, warn = FALSE, encoding = "UTF-8")) {
    line <- trimws(line)
    if (!nzchar(line) || grepl("^[#;]", line)) next
    if (grepl("^\\[", line)) {
      section <- sub("\\].*$", "", substring(line, 2))
      next
    }
    separator <- regexpr("[=:]", line)[1]
    if (section != "" && separator > 0) {
      key <- trimws(substr(line, 1, separator - 1))
      value <- trimws(substring(line, separator + 1))
      sections[[section]][key] <- value
    }
  }
  sections
}

# Returns a list: path, analyses_dir, projects, samples (label -> identifier), files, layout.
load_config <- function(explicit, script_dir) {
  candidates <- c(explicit, Sys.getenv("CDNA_CONFIG"), "config.ini", file.path(script_dir, "config.ini"))
  candidates <- candidates[!is.null(candidates) & nzchar(candidates)]
  candidates <- candidates[file.exists(candidates) & !dir.exists(candidates)]
  if (!length(candidates)) {
    stop("No configuration file found. Copy config.example.ini to config.ini, or use --config / CDNA_CONFIG.")
  }
  path <- candidates[1]
  ini <- read_ini(path)
  required <- function(section, key) {
    value <- ini[[section]][key]
    if (length(value) != 1 || is.na(value) || !nzchar(value)) {
      stop("Missing [", section, "] ", key, " in ", path)
    }
    unname(value)
  }
  analyses_dir <- Sys.getenv("CDNA_ANALYSES_DIR")
  if (!nzchar(analyses_dir)) analyses_dir <- required("paths", "analyses_dir")
  projects <- ini[["projects"]]
  samples <- ini[["samples"]]
  if (!length(projects) || any(!nzchar(projects))) stop("Missing [projects] in ", path)
  if (!length(samples) || any(!nzchar(samples))) stop("Missing [samples] in ", path)
  list(
    path = path,
    analyses_dir = analyses_dir,
    projects = projects,
    samples = samples,
    files = list(
      bam = required("files", "bam"),
      global_coverage = required("files", "global_coverage")
    ),
    layout = list(
      bam_dir = required("layout", "bam_dir")
    )
  )
}

# Project order and colors shared by the figures (labels come from the configuration).
standard_project_colors <- c("cDNA_InHouse" = "#0072B2", "cDNA_ONT" = "#D55E00")

order_projects <- function(projects) {
  projects[c(intersect(names(standard_project_colors), names(projects)),
             setdiff(names(projects), names(standard_project_colors)))]
}

project_colors_for <- function(labels) {
  colors <- setNames(rep(unname(standard_project_colors), length.out = length(labels)), labels)
  known <- intersect(labels, names(standard_project_colors))
  colors[known] <- standard_project_colors[known]
  colors
}
