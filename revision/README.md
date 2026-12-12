# `revision/` — reproduction code for the coverage revision

This directory rebuilds every table of results, every figure and every result quoted in the main
text and the appendix of

> M. E. Karim. *How treatment assignment in a plasmode benchmark changes confidence-interval
> coverage and estimator rankings.* (author-review edition; not submitted)

from files that are shipped here. Design constants (the floors, the analyst's bounds, the numbers
of datasets requested) and the tables that define the estimators, the experiments and the
performance measures are typed in the LaTeX sources of the paper. This directory adds nothing to,
and changes nothing in, the study engine (`engine/`) that produced the archived simulations.

There are three separate paths. Only the first is needed to reproduce the paper.

| Path | Needs | What it does |
|---|---|---|
| 1. Rebuild (one command) | base R; the files in `revision/inputs/` | tables, figures, numbers, manifest |
| 2. Verification of the shipped inputs (optional) | the archived chunk files, or the cohort file | regenerates `revision/inputs/` and checks it against the archive and the engine |
| 3. Patient-grouped fold experiment (optional, **not run**) | the cohort file; a cluster | the experiment specified in `experiment/PROTOCOL.md` |

No file in this directory contains a patient-level record, a simulated dataset, a credential or
a machine-specific path.

## 1. Rebuild

```sh
Rscript revision/build_all.R                       # inputs: revision/inputs, products: revision/generated
Rscript revision/build_all.R --in revision/inputs --out /some/new/empty/dir
```

Base R 4.5.1 with `tools::sha256sum` is sufficient. Earlier versions without that function need `digest` or the `sha256sum` executable; no package is installed or loaded, the cohort is not
needed, and nothing is downloaded. The build takes less than two minutes. It runs, in this order,

| Script | Products |
|---|---|
| `R/02_verify_summaries.R` | `verification_summaries.csv`: the shipped records reproduce every row of the published summary files `output/results/regmode_summary.csv` and `crossfit_summary.csv` |
| `R/03_display1_crossfit.R` | in-sample against out-of-fold coverage: `table_display1*.tex`, `fig_display1.pdf`, `fig_coverage_curve.pdf`, `display1_*.csv`, `coverage_curve*.csv` |
| `R/04_display2_rankings.R` | rankings under the two outcome models: `table_display2*.tex`, `fig_display2.pdf`, `display2_*.csv` |
| `R/07_performance_all.R` | every estimator in every cell, with Monte Carlo standard errors: `performance_all.csv`, `failures*.csv`, `table_grid_supp.tex`, `table_cells_supp.tex`, `table_failures_supp.tex` |
| `R/08_clipping.R` | propensity floor: `table_clipping*.tex`, `table_limits_supp.tex`, `table_ipwrow_supp.tex`, `table_ipwcheck_supp.tex`, `table_floorsweep_supp.tex`, `table_gbound_supp.tex`, `table_package_supp.tex`, `fig_clipping.pdf`, `clipping_table.csv`, `limits_vs_saved.csv`, `tmle_bounds.csv`, `ipw_check_comparison.csv` |
| `R/09_support.R` | identification and covariate resolution; repeated patients: `table_support*.tex`, `table_duplicates_supp.tex`, `fig_support.pdf`, `support_table.csv` |
| `R/10_numbers.R` | `numbers.tex` (one LaTeX macro per number quoted in the text) and `numbers.csv` (macro, value, source file, selector) |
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

## 3. Patient-grouped fold experiment (optional, not run)

`experiment/PROTOCOL.md` specifies the experiment; `experiment/grouped_fold_runner.R` runs one
chunk of one design and `experiment/grouped_fold_summary.R` analyses a complete run. The full run
is about 1,000 to 1,300 core-hours and has not been done. No result of it appears in the paper.

```sh
Rscript revision/experiment/grouped_fold_runner.R --cohort data/rhc.rds --design ST --chunk 1
Rscript revision/experiment/grouped_fold_runner.R --cohort data/rhc.rds --design GT --chunk 1
Rscript revision/experiment/grouped_fold_summary.R        # reports only when all 32 chunks are complete
```

`--smoke` (with `--first 1`) fits one dataset with a reduced learner library to check that the
code runs and that the fold assertions hold. Its output is marked as a smoke run and the summary
script will not report performance from it.

## Conventions

- Every script takes `--in` and `--out` (defaults `revision/inputs` and `revision/generated`) and
  can be called from any working directory.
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

## Interpreting and checking the new diagnostics

The two full-resolution, sampled-treatment out-of-fold rows of `coverage_curve_summary.csv`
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
