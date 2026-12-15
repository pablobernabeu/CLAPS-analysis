#!/usr/bin/env Rscript
# stage2/02_affectedness.R
# ---------------------------------------------------------------------------
# Stage 2, step 2 of 5: the affectedness predictor.
#
# For each variety, takes the mean affectedness rating of each verb over the
# analysed raters and both AGENT versions (pooling the raters of a variety's
# teams, where it has several), and centres the means and divides them by two of their
# SDs (Gelman, 2008). It also tabulates the spread of the verbs' mean ratings, for
# the report; no variety is left out on the strength of it.
#
# Writes:
#   processed/verb_affectedness.csv   per variety and verb: mean rating, scaled score
#   results/affectedness_summary.csv  per variety: number of verbs, mean, SD, range
#
# Usage (from design_analysis/):
#   Rscript stage2/02_affectedness.R [--dry-run]
# ---------------------------------------------------------------------------
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
})
source("R/03_define_priors.R")
source("R/14_stage2.R")

args <- commandArgs(trailingOnly = TRUE)
cfg <- stage2_settings(stage2_config(), dry_run = "--dry-run" %in% args)
P <- cfg$paths

rat <- readr::read_csv(file.path(P$processed, "ratings_analysed.csv"), show_col_types = FALSE)
means <- verb_affectedness(rat)
scaled <- scale_verb_affectedness(means)
spread <- affectedness_summary(means)

readr::write_csv(scaled, file.path(P$processed, "verb_affectedness.csv"))
readr::write_csv(spread, file.path(P$results, "affectedness_summary.csv"))

message(sprintf("[stage2:02] affectedness scores for %d varieties; SD of the verbs' means %.2f to %.2f",
                nrow(spread), min(spread$sd_verb_means), max(spread$sd_verb_means)))
