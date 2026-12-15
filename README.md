# CLAPS: analysis materials for the Registered Report

CLAPS (A Crosslinguistic Approach to Passive Semantics) asks whether the acceptability of
passive sentences tracks how strongly the event affects the person it happens to, more than
the acceptability of actives and pseudo-passives does, and whether this holds across languages.
Teams in at least 25 languages will each collect acceptability judgments from 60 to 80
participants and affectedness ratings from 20 more. This repository holds the analysis registered in the
Stage 1 Registered Report, the design analysis behind its sampling plan, and the report of
that design analysis.

> **Data.** No participant data are included here. The English, Norwegian and Turkish pilot data
> are on Zenodo, at https://doi.org/10.5281/zenodo.23440787. The design analysis rests on
> simulated data, and the summaries it reads are under `outputs/`. Scripts that process the pilot
> data are included for transparency but cannot be run without them.

## The hypotheses

| | Coefficient | Prediction | Tested on |
|---|---|---|---|
| H1 | Active by affectedness interaction | Negative: the affectedness slope is steeper for passives than for actives | The mean across all languages |
| H2 | Pseudo-passive by affectedness interaction | Negative: the slope is steeper for passives than for pseudo-passives | The mean across the languages with a pseudo-passive |

Each language is analysed with a Bayesian cumulative-logit mixed-effects model, and the
per-language estimates are combined in a Bayesian random-effects meta-analysis. Each hypothesis
is decided by a one-sided Bayes factor against the null that the mean across languages is
zero: 10 or more is strong evidence for it, 1/10 or less strong evidence for no effect, and
anything in between is inconclusive. In the code and output files, H1 and H2 carry the labels
`h1b` and `h2b`.

## The registered analysis

`stage2/` holds the confirmatory analysis as five numbered scripts, run in this order from the
repository root:

| Order | Script | What it does |
|---|---|---|
| 1 | `stage2/01_check_and_exclude.R` | Checks the teams' data, applies the registered exclusions and keeps the registered samples |
| 2 | `stage2/02_affectedness.R` | Builds the affectedness predictor |
| 3 | `stage2/03_fit_language_models.R` | Fits each language's model by the registered ladder |
| 4 | `stage2/04_meta_analysis.R` | Tests H1 and H2 |
| 5 | `stage2/05_robustness_single_model.R` | Robustness check: a single model across languages |

`stage2/README.md` describes the input format, the decisions each step makes and the cluster
scripts, and `stage2/dry_run/` runs every step end to end on simulated data. The functions are
in `R/14_stage2.R`, and their tests in `tests/testthat/test-stage2.R`. The registered settings
are in the `stage2` block of `config/analysis_config.yaml`.

## The design analysis

With 25 languages, 19 of them with a pseudo-passive, and 60 participants per language, the
minimum, the registered test reaches a Bayes factor of 10 in 81% of simulated studies for H1 and
91% for H2 at the estimated effect sizes, rising to 96% and 99% with 40 languages
(`outputs/design_summary_pilot/klanguage_registered_participants_languages_point_bands_none_known_onesided.csv`,
from `scripts/run_klanguage_registered.R --test=onesided --known=none --mode=point
--n-participants=80,60`). With 80 participants, none of these rates changes by as much as half
a percentage point. The
simulations draw every language from a population whose mean and between-language spread are
estimated from the seven languages measured so far: the three CLAPS pilots (English, Norwegian
and Turkish) and the four further languages of Ambridge, Arnon and Bekman (2023). The report
also gives the rates allowing for uncertainty about that mean and spread, and the rate of
misleading evidence when there is no effect.

## The report

`reports/CLAPS_preliminary_sample_size_analysis_<date>.pdf` is the current report, and
`reports/preliminary_sample_size_analysis.qmd` its source. The public source reads only the
summaries committed under `outputs/`, a disclosure-reviewed raster of its first figure and
aggregate sample counts, so it rebuilds without participant data. With R, Quarto and a LaTeX
distribution installed, restore the locked R environment and render from the repository root:

```sh
Rscript -e "renv::restore(prompt = FALSE)"
quarto render reports/preliminary_sample_size_analysis.qmd
```

The rebuild should reproduce the content, tables and pagination of the committed PDF, though not
byte for byte: the source carries the render date, TeX records creation metadata, and the public
build embeds the raster of Figure 1 where the private build draws it from the pilot ratings.

## The Supplementary Information

`reports/CLAPS_supplementary_information.pdf` is the Supplementary Information of the Stage 1
Registered Report. It reports the English, Norwegian and Turkish pilot studies in full: their
recruitment and exclusions, measures and descriptive statistics, and the individual-language
model fitted to each language, with its convergence and its estimates of the two interactions.
Its source reads the pilot data, so only the PDF is included. The model summaries behind its
tables are in `outputs/design_summary_pilot/pilot_fit_parameters.csv` and
`outputs/design_summary_pilot/pilot_fit_diagnostics.csv`.

## Repository structure

```
stage2/    The registered Stage 2 analysis, numbered in run order
R/         Analysis modules (model formulas, priors, ladder, meta-analysis, ...)
scripts/   Runnable scripts of the design analysis (fitting, simulation, aggregation, ...)
hpc/       SLURM batch and array scripts (University of Oxford ARC)
config/    YAML and CSV configuration, including the design grids and the language table
reports/   Report source and PDF, Supplementary Information PDF, citation style
outputs/   Aggregated design-analysis results (CSV)
tests/     Unit tests
docs/      Pipeline, submission and preregistration documentation
references.bib, renv.lock, targets.R
```

## Priors

Every reported result uses the `primary` prior regime in `R/03_define_priors.R`: zero-centred
normal priors on the focal slopes, so that neither sign is favoured. The `weak`,
`literature_centred` and `heavy_tailed` regimes in the same file were used only to check the
design analysis's sensitivity to the priors.

## Compute

The fits run CPU-only on the University of Oxford's ARC cluster. The `hpc/` scripts use
placeholder identifiers (`PROJECT_ID`, `PROJECT_GROUP`) in place of a specific allocation; set
these for your own project before use.
