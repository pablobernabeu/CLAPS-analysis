#!/usr/bin/env Rscript
# stage2/01_check_and_exclude.R
# ---------------------------------------------------------------------------
# Stage 2, step 1 of 5: check the teams' data and apply the registered exclusions.
#
# Reads every *acceptability*.csv and *ratings*.csv file in the raw directory (the
# canonical format described in stage2/README.md), checks them, applies the three
# exclusion criteria of the Stage 1 report to both tasks, and keeps the registered
# samples: at most 80 participants and 20 raters per team (the first to complete the
# task), and at least 60 participants and 20 raters per variety, the teams of a variety
# together. A variety below either minimum, or with a team outside the registered
# range of verbs, goes no further. Where several teams test one variety, their data are
# combined, with participant codes made distinct by prefixing each team's label.
#
# Writes, under the processed and results directories of config/analysis_config.yaml:
#   processed/acceptability_analysed.csv   trials of the analysed participants
#   processed/ratings_analysed.csv         trials of the analysed raters
#   results/exclusions_acceptability.csv   every participant, with each criterion
#   results/exclusions_ratings.csv
#   results/samples.csv                    per team: recruited, excluded, analysed, and
#                                          whether its variety is analysed
#
# Usage (from design_analysis/):
#   Rscript stage2/01_check_and_exclude.R [--dry-run]
# ---------------------------------------------------------------------------
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
})
source("R/02_preprocess_factors.R")
source("R/03_define_priors.R")
source("R/14_stage2.R")

args <- commandArgs(trailingOnly = TRUE)
cfg <- stage2_settings(stage2_config(), dry_run = "--dry-run" %in% args)
P <- cfg$paths
dir.create(P$processed, recursive = TRUE, showWarnings = FALSE)
dir.create(P$results, recursive = TRUE, showWarnings = FALSE)
lang <- read_language_table(cfg$languages_table)

read_task <- function(pattern) {
  files <- list.files(P$raw, pattern = pattern, full.names = TRUE)
  if (!length(files)) stop("[stage2] no files matching ", pattern, " in ", P$raw)
  dplyr::bind_rows(lapply(files, function(f) {
    readr::read_csv(f, show_col_types = FALSE, col_types = readr::cols(.default = "c"))
  }))
}
acc <- validate_task_data(read_task("acceptability.*[.]csv$"), "acceptability")
rat <- validate_task_data(read_task("ratings.*[.]csv$"), "ratings")
acc$Attention_Target <- as.integer(acc$Attention_Target)
rat$Attention_Target <- as.integer(rat$Attention_Target)

unknown <- setdiff(unique(c(acc$Variety, rat$Variety)), lang$variety)
if (length(unknown)) {
  stop("[stage2] varieties not in ", cfg$languages_table, ": ", paste(unknown, collapse = ", "),
       ". Add them, with their Glottolog language and family, before running.")
}

# The order in which participants completed the task, needed only if a team has more
# included participants than the registered maximum. Where a variety has several teams, it
# also needs a Team column.
order_file <- file.path(P$raw, "sessions.csv")
sessions <- if (file.exists(order_file)) {
  readr::read_csv(order_file, show_col_types = FALSE, col_types = readr::cols(.default = "c")) |>
    dplyr::mutate(Session_Order = as.numeric(Session_Order))
} else {
  NULL
}

X <- cfg$exclusions
S <- cfg$samples
excl_acc <- participant_exclusions(acc, "acceptability", X$attention_trials$acceptability,
                                   X$attention_min_correct, X$straightline_share) |>
  cap_sample(S$acceptability$min, S$acceptability$max, sessions)
excl_rat <- participant_exclusions(rat, "ratings", X$attention_trials$ratings,
                                   X$attention_min_correct, X$straightline_share) |>
  cap_sample(S$ratings$min, S$ratings$max, sessions)

# Verbs per team, since each team chooses its own 60 to 72.
verbs <- acc |>
  dplyr::filter(Trial_Type == "test") |>
  dplyr::group_by(Variety, Team) |>
  dplyr::summarise(n_verbs = dplyr::n_distinct(Verb), .groups = "drop") |>
  dplyr::mutate(verbs_in_range = n_verbs >= S$min_verbs & n_verbs <= S$max_verbs)
verbs_ok <- tapply(verbs$verbs_in_range, verbs$Variety, all)
summ <- function(e, what) {
  e |>
    dplyr::group_by(Variety, Team) |>
    dplyr::summarise(recruited = dplyr::n(), incomplete = sum(incomplete),
                     failed_attention = sum(failed_attention), straightlined = sum(straightlined),
                     excluded = sum(excluded), analysed = sum(analysed), .groups = "drop") |>
    dplyr::rename_with(~ paste0(what, "_", .x), -c(Variety, Team))
}
samples <- dplyr::full_join(summ(excl_acc, "acc"), summ(excl_rat, "rat"), by = c("Variety", "Team")) |>
  dplyr::left_join(verbs, by = c("Variety", "Team")) |>
  dplyr::mutate(
    variety_analysed = Variety %in% attr(excl_acc, "complete") & Variety %in% attr(excl_rat, "complete") &
      Variety %in% names(verbs_ok)[verbs_ok]
  )

keep <- unique(samples$Variety[samples$variety_analysed])
by_key <- c("Variety", "Team", "Participant")
ids_acc <- excl_acc |> dplyr::filter(analysed, Variety %in% keep) |> dplyr::select(dplyr::all_of(by_key))
ids_rat <- excl_rat |> dplyr::filter(analysed, Variety %in% keep) |> dplyr::select(dplyr::all_of(by_key))
readr::write_csv(combine_teams(dplyr::semi_join(acc, ids_acc, by = by_key)),
                 file.path(P$processed, "acceptability_analysed.csv"))
readr::write_csv(combine_teams(dplyr::semi_join(rat, ids_rat, by = by_key)),
                 file.path(P$processed, "ratings_analysed.csv"))
readr::write_csv(excl_acc, file.path(P$results, "exclusions_acceptability.csv"))
readr::write_csv(excl_rat, file.path(P$results, "exclusions_ratings.csv"))
readr::write_csv(samples, file.path(P$results, "samples.csv"))

all_varieties <- unique(samples$Variety)
message(sprintf("[stage2:01] %d of %d varieties analysed: %s", length(keep), length(all_varieties),
                paste(keep, collapse = ", ")))
if (length(setdiff(all_varieties, keep))) {
  message("[stage2:01] below the minimum sample or outside the verb range, so not analysed: ",
          paste(setdiff(all_varieties, keep), collapse = ", "))
}
