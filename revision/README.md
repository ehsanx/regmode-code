# `revision/` — reproduction code for the coverage revision

Companion to M. Ehsan Karim, *Treatment assignment, patient grouping and confidence interval coverage in a plasmode simulation*.

The supplied inputs rebuild the two numerical article tables, the diagnostic figure, both numerical supplements and the values used in the text. The manuscript supplies the illustrative schematic, recommendations, definitions and captions. The original simulation engine is unchanged.

There are three separate paths. Only the first is needed to reproduce the paper.

| Path | Needs | What it does |
|---|---|---|
| 1. Rebuild (one command) | base R; the files in `revision/inputs/` | tables, figures, numbers, manifest |
| 2. Verification of the shipped inputs (optional) | the archived chunk files, or the cohort file | regenerates `revision/inputs/` and checks it against the archive and the engine |
| 3. Audit or refit the grouped comparison | original ZIP for an archive audit or cohort and packages for refitting | [Production guide](grouped/README.md) |

No file in this directory contains a patient-level record, a simulated dataset, a credential or
a machine-specific path.

## 1. Rebuild

```sh
Rscript revision/build_all.R                       # inputs: revision/inputs, products: revision/generated
Rscript revision/build_all.R --in revision/inputs --out /some/new/empty/dir
```

Base R 4.5.1 with `tools::sha256sum` is sufficient. Earlier versions without that function need `digest` or the `sha256sum` executable; no package is installed or loaded, the cohort is not
needed, and nothing is downloaded. The build takes less than two minutes. The steps run in this order.

| Script | Products |
|---|---|
| `R/02_verify_summaries.R` | `verification_summaries.csv`: the shipped records reproduce every row of the published summary files `output/results/regmode_summary.csv` and `crossfit_summary.csv` |
| `R/03_display1_crossfit.R` | within-dataset and between-design contrasts, interval coverage and maxima: `table_display1*.tex`, `fig_display1.pdf`, `fig_coverage_curve.pdf`, `display1_*.csv`, `coverage_curve*.csv` |
| `R/03b_interval_widths.R` | SI 2, panel B of the original row-wise comparison, reported SE and empirical SD contrasts with bootstrap uncertainty, normal reference and average coverage over the compatible interval |
| `R/04_display2_rankings.R` | rankings under the two outcome models: `table_display2*.tex`, `fig_display2.pdf`, `display2_*.csv` |
| `R/07_performance_all.R` | every estimator in every cell, with Monte Carlo standard errors: `performance_all.csv`, `failures*.csv`, `table_grid_supp.tex`, `table_cells_supp.tex`, `table_failures_supp.tex` |
| `R/08_clipping.R` | propensity floor: `table_clipping*.tex`, `table_limits_supp.tex`, `table_ipwrow_supp.tex`, `table_ipwcheck_supp.tex`, `table_floorsweep_supp.tex`, `table_gbound_supp.tex`, `table_package_supp.tex`, `fig_clipping.pdf`, `clipping_table.csv`, `limits_vs_saved.csv`, `tmle_bounds.csv`, `ipw_check_comparison.csv` |
| `R/09_support.R` | identification and covariate resolution; repeated patients: `table_support*.tex`, `table_duplicates_supp.tex`, `fig_support.pdf`, `support_table.csv`, `support_paired.csv`, `table_support_paired.tex` |
| `R/09b_grouped.R` through `09f_pairs.R` | Paired comparisons, algebra checks, group_*.csv, group_*.tex, fig_grouped.pdf, fig_group_peaks.pdf and fig_floor.pdf |
| `R/10_numbers.R` and `10b_group_numbers.R` | `numbers.tex` (generated LaTeX values used by the paper and supplement) and `numbers.csv` (macro, value, source file, selector) |
| `R/11_manifest.R` | `MANIFEST.csv` (SHA-256 and size of every input, code and output file; text files are hashed with CR LF read as LF, so the values do not depend on how git checked the files out), `build_info.csv`, `provenance.tex` |

A number that cannot be derived from the inputs, or a statement in the text that the inputs no
longer support (the scripts assert several), stops the build.

To compare a rebuild with another build, for example with the products used to typeset the paper:

```sh
Rscript revision/R/12_compare_outputs.R --a <dir of build 1> --b <dir of build 2>
```

Tables and data files must be identical byte for byte. Figure PDFs embed their creation time, so
they are compared page by page after rasterization (needs `pdftoppm` from poppler). The two
manifests are compared row by row; for two builds of the same revision only the rows of the figure
files differ.

### Shipped inputs (`revision/inputs/`)

| File | Content |
|---|---|
| `records_main.csv.gz` | one row per cell and simulated dataset of the main and resolution grids (24 cells x 1,000): data seed, fit seed, and the estimate and standard error of each estimator |
| `records_crossfit.csv.gz` | the same for the out-of-fold experiment (3 cells x 500) |
| `cells.csv` | one row per cell: design, floor, outcome model, confounding multiplier, resolution, design truth, number of chunks and datasets, failure counters |
| `archive_provenance.csv` | one row per archived chunk file: SHA-256, seeds, R version, operating system, package versions, loaded packages |
| `engine_tree_comparison.csv` | definition-by-definition comparison of `engine/` with the two copies uploaded to the cluster for the archived runs |
| `design/design_*.csv` | calculations on the cohort, aggregates only: design truths, cohort description, propensity histogram, clipping sweep, large-sample limits, support by resolution, repeated-patient frequencies, one example dataset per design (counts), the reusable package's calibration convention, the simulation check of the IPW limit |
| `design/verification_regeneration.csv` | agreement between datasets regenerated from seeds and the archived estimates |

The records hold estimates, standard errors and seeds. They do not hold covariates, treatments,
outcomes, fold assignments or nuisance predictions; the archived chunk files do not hold them
either.

## 2. Verification of the shipped inputs (optional)

From the archived chunk files (856 `*.rds` files; not in this repository):

```sh
Rscript revision/R/01_records_from_archive.R --main-archive <dir> --crossfit-archive <dir>
Rscript revision/R/01b_compare_engine_trees.R --trees <main engine dir>,<out-of-fold engine dir>
```

From the cohort file (built by `Rscript data-raw/prepare_rhc.R`, which downloads the right heart
catheterization data from its public source; the file is not redistributed):

```sh
Rscript revision/R/05_design_calculations.R --cohort data/rhc.rds     # design/*.csv
Rscript revision/R/05b_ipw_limit_check.R   --cohort data/rhc.rds --J 4000   # design/design_ipw_check.csv
Rscript revision/R/06_verify_regeneration.R --cohort data/rhc.rds     # design/verification_regeneration.csv
```

`05`, `05b` and `06` use the unmodified study generator and estimator code in `engine/` and need
the packages that the engine loads (`Rscript engine/install_deps.R`). They write aggregates only.
`05b` takes one to two hours on four cores and is resumable; the shipped
`design/design_ipw_check.csv` was produced with `--J 4000 --big-m 1e9 --big-reps 5 --workers 4` under
R 4.5.1 in about 80 minutes, and the file records the R version and the number of datasets attempted
in every row. `06` recomputes the estimators that have no random component; the super learner fits
are not recomputed.

### Seed overlap in the historical IPW check

The follow-up used the saved schedule in 05b. At the 0.10 floor with additive outcomes,
seeds 624000001 through 624000020 also occur in main-grid cell c06. Each run has
distinct seeds internally. Report each run with its own MCSE. The two means are
dependent, so the code omits independent-run tests. Script 08 checks the same-cell
intersection for each floor and model. To give one descriptive estimate per seed it
keeps the 3,992 finite follow-up results and excludes the 20 matching records from
the 999 finite archived results. This gives 4,971 results and a bias of +0.423 risk
percentage points. No combined SE is used. The older CSV column prefix new refers
to the follow-up. This check is separate from the grouped comparison at floor 0.05.

## 3. Completed grouped comparison

Run the ordinary build above. The [production guide](grouped/README.md) maps the files to the tables, figures, input checks and optional refitting. The earlier files in `experiment/` document the development runner. Use `grouped/` for the implementation that produced the reported results. The analysis uses aggregate records with no individual patient fields.

The number generator uses the full precision of the inputs for calculations. In statements that give hard limits, it rounds lower endpoints down and upper endpoints up, then checks that the printed numbers enclose the source values. Estimates and explicitly approximate descriptions use nearest rounding. The 21-target calculation uses the unrounded event limit and expresses both confidence bounds as percentages.

## Conventions

- Run the examples from the repository root. The main driver locates its own directory and
  accepts `--in` and `--out`. Standalone scripts use `REVISION_DIR` (default `revision`)
  and have individual options. To compare builds run
  `Rscript revision/R/12_compare_outputs.R --a path/to/first --b path/to/second`.
  Install Poppler (`pdftoppm`) for visual comparisons of the generated plots.
- The unit of every summary is the simulated dataset. Point summaries use the datasets with a
  finite estimate; coverage uses the datasets with a finite estimate and standard error. Counts
  are in `performance_all.csv` (`n_attempt`, `n_est`, `n_cov`) and `failures*.csv`.
- Intervals are estimate plus or minus 1.96 standard errors, as in the archived aggregation.
- Estimator keys: `unadj`, `gcomp`, `subclass` (propensity subclassification; no interval), `ipw`,
  `aipw`, `tmle_glm` (logistic nuisance models); `aipw_sl`, `tmle_sl` (super learner, in-sample
  predictions); `tmle_sl_gb01`, `tmle_sl_gb10` (TMLE with propensity bounds 0.01 and 0.10);
  `aipw_cf`, `tmle_cf` (super learner, out-of-fold predictions).
- Two kinds of propensity bound are kept apart in every file: the *floor* of the
  generated-treatment design (`delta`, `floor`) and the *bounds applied by an estimator* to its
  estimated propensity (`analyst`, `gbound`).

## Locating the revised displays

| Location | Rebuild products |
|---|---|
| Figure 1, Table 1 and Box 1 | The article supplies the hypothetical example, literature comparison and recommendations. |
| Tables 2 and 3, Figure 2 | group_primary.tex, group_hybrid.tex and fig_grouped.pdf. Data come from group_paired_coverage_contrasts, group_interaction, group_hybrid, group_prediction and group_performance_by_arm. |
| SI 1 A and B | design inputs, group_all, group_contrasts, group_bootstrap, group_prediction and group_warnings |
| SI 1 C and D | group_mixture, group_variance, group_accuracy, group_exchange, group_peaks, group_bounds and fig_group_peaks |
| SI 1 E and F | group_nonlinear, group_resolution, group_floor, group_validation, fig_floor, production_sources, build_info and MANIFEST |
| SI 2 | Scripts 03–04 and 07–09 produce the historical cells, full grid, failures, ranking contrasts, floor sweeps, calibration and resolution results. Use group_exchanges for both assignment rules and group_fits for the fluctuation regressions. |

Script 09b sources 09f_pairs.R for complete paired diagnostics. In group_accuracy,
width_B_pp and width_C_pp equal 3.92 times mean SE times 100. Shared widths use
one empirical SD per procedure and rule. Those coverage fields are proportions
without binomial SEs. Group_exchange shows the second state minus the first
in pp, with both directions of discordance. The first letter selects the
estimate, the second its SE. Group_gaps is AIPW minus TMLE coverage in pp.
The legacy group_fits and group_paired CSV differences use the reverse order.
The typeset coverage gaps reverse those old signs. Point regressions retain
TMLE minus AIPW. The historical support_paired.tmle_minus_aipw is also reversed
and multiplied by 100 in the new tables. These sign choices leave the inputs intact.

The source marker in REVISION.txt identifies exported code independently of the
enclosing Git directory. Script 11 checks the SHA-256 of each supplied production
component against grouped/SHA256SUMS. Paths starting with engine/ refer to the
repository root and PROTOCOL.md is in revision/experiment/. Text hashes normalize
CRLF to LF. The checked flag in production_sources.csv excludes omitted items.
The original production release identifier is the SHA-256 of the list itself.
The companion commit and the production engine revision are separate identifiers.

The six recorded-treatment procedures are TMLE and AIPW with fits A, B and C.
Their maximum-coverage upper limits use a one-sided tail of 0.05/6 per procedure.
Script 03 preserves the earlier two-method calculation with fit A for historical checks.
The former coverage curve and the preliminary duplicate table are also retained for
comparison. Use the measured training-copy rates in group_prediction.csv for the paper.

The estimators start from the same Super Learner predictions. AIPW uses a propensity
bounded to [0.025, 0.975] and its complement. For this binary outcome the tmle 2.1.1
call supplies a lower bound of 0.025 separately for each arm. Script 09b bounds the
consequences of changing only AIPW to use the latter convention. Script 09c checks
the algebra on fixed examples. Neither step reruns a learner.

## Earlier row-wise analyses and width diagnostics

The original paired comparison and the coverage contrasts use the saved estimates and standard errors.
In the original width files, coverage values are proportions. Tables and text express coverage differences in percentage points.

| File | Comparison and unit |
|---|---|
| `display1_paired.csv` | Original out-of-fold minus in-sample comparison on the same datasets within each cell |
| `display1_designs.csv` | Generated minus recorded treatment at full resolution, with independent simulation streams. The last row compares the two paired estimator differences across designs. |
| `display1_estimators.csv` | Out-of-fold TMLE minus AIPW within each design. The SD of the paired estimates uses the same finite pairs. |
| `display1_widths.csv` | Full-resolution interval comparisons and the normal reference for coverage with an empirical SD. Differences are GT minus ST. |
| `display1_areas.csv` | Mean interval length, mean intersection length and estimated uniform average coverage for the two recorded-treatment out-of-fold procedures |
| `support_paired.csv` | In-sample TMLE minus AIPW within each resolution and design, with logistic TMLE coverage and its denominator alongside |

Script 03 checks for overlapping seeds across the two full-resolution designs.
For independent designs it adds the sample variances of the coverage scores divided by
their respective sample sizes. For paired contrasts, scripts 03 and 09 use the sample SD
of the within-dataset indicator differences divided by the square root of the pair count.
For the original width comparison, script 03b retains each estimate and substitutes
the empirical SD of the estimates within its design and procedure for the reported SE.
The SD is shared across intervals. A binomial MCSE for independent indicators would
ignore its estimation. We resample complete simulation records 20,000 times within
each design independently (base R, Mersenne-Twister, Rejection sampling, seed 124301,
ST then GT, sorted dataset IDs). Each draw uses the same indices for all procedures
within a design. We resample all attempts, omit failed fits by procedure, recompute
the SD and coverage, and take the sample SD of the resulting GT minus ST differences.
The estimated SD is a retrospective diagnostic. This step never refits a learner.
The normal reference uses the observed bias divided by the empirical SD.

To average coverage uniformly across compatible targets, script 03b intersects
each recorded-treatment interval with the identification interval in
`design/design_support.csv`, then divides the mean intersection length by the
identification width. This estimate differs from the confidence bound for 21 discrete
targets and from the simultaneous upper limits for the two maxima. Quantities in
both CSVs use the risk or proportion scale. Script 10 and the tables handle rounding.

Script 10 reads mean standardized blood pressure below the 0.05 floor from
`design/design_cohort.csv`, an aggregate produced by script 05.

The two full-resolution, recorded-treatment out-of-fold rows of `coverage_curve_summary.csv`
give the largest overlap count of the closed intervals and simultaneous upper limits for the
two population maxima. Script 03 scans all lower endpoints. It uses a one-sided tail probability
of 0.025 per method and checks the beta quantile against binomial inversion. The plotting grid
is only for drawing the curves. Script 04 gives the paired logistic minus super learner TMLE
contrast in the two nonlinear cells (c02 and c10). The common summary code uses dataset-level
linearization for SD and RMS SE / SD, retaining within-dataset covariance.

To check the study-size IPW denominators with the cohort and study dependencies installed, run

```sh
Rscript revision/R/05c_verify_ipw_failures.R --cohort data/rhc.rds
```

The check replays the bootstrap indices for every attempted seed, refits the propensity on
resamples with a constant binary column and verifies that those failures exhaust the missing
counts in each cell. It does not regenerate the successful IPW estimates.
