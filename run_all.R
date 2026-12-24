# =============================================================================
#  run_all.R
#  Reproduces all tables, statistical logs, robustness checks, and PDF figures
#  from the de-identified survey exports in data/raw/.
#
#  Usage (from repository root):
#    Rscript run_all.R
# =============================================================================

required_pkgs <- c(
  "dplyr", "tidyr", "readr", "purrr", "ggplot2",
  "ARTool", "emmeans", "lme4", "lmerTest",
  "psych", "BayesFactor", "FSA", "see", "effectsize", "Hmisc"
)
missing_pkgs <- required_pkgs[!vapply(required_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs) > 0) {
  stop("Install missing CRAN packages before running: install.packages(c(",
       paste(sprintf('"%s"', missing_pkgs), collapse = ", "), "))", call. = FALSE)
}

dir.create("results/tables", recursive = TRUE, showWarnings = FALSE)
dir.create("results/revision", recursive = TRUE, showWarnings = FALSE)
dir.create("figures", recursive = TRUE, showWarnings = FALSE)
dir.create("plots", recursive = TRUE, showWarnings = FALSE)

scripts <- c(
  "analysis/01_primary_analysis.R",
  "analysis/02_addendum_models.R",
  "analysis/03_revision_models.R",
  "analysis/04_publication_figures.R",
  "analysis/05_corpus_summary.R"
)

for (sc in scripts) {
  cat("\n=============================================================================\n")
  cat("RUNNING:", sc, "\n")
  cat("=============================================================================\n")
  source(sc, local = new.env(parent = globalenv()))
}

cat("\nAll analyses and publication figures reproduced successfully.\n")
