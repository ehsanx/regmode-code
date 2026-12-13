# Reproduction files for the RHC plasmode study

**Current paper** — M. Ehsan Karim, *Treatment assignment and confidence interval coverage in plasmode simulations for causal inference*.

Start with the [revision guide](revision/README.md). From the extracted directory, run
`Rscript revision/build_all.R` to rebuild the numerical results, tables and figures in
`revision/generated/` using base R and the supplied inputs. No patient file or remote
access is needed for this step. See `build_info.csv` and `MANIFEST.csv` in that output
directory for provenance. The Git archive records its commit in `REVISION.txt`.

The rebuild includes the post hoc interval-width comparison and bootstrap MCSEs
from saved simulation records. The [analysis guide](revision/README.md) describes
the resampling unit, seed, denominators and calculation of average coverage.

## Earlier preprint and original engine

The sections below describe the original simulation workflow for *A Plasmode Benchmark
Can Refute but Cannot Certify*. Use the revision guide above for the present paper.
The original engine generates the study data. The separate reusable R package is not a
dependency.

## What is here

```
engine/                     the simulation engine (run from the repo root via env vars)
  regular_plasmode.R          the regular-plasmode data-generating process
  scenarios.R                 the design grid (main 24-cell + granularity + cross-fit)
  estimators.R                the 10 estimator arms + the cross-fit arms
  sl_nuisance.R               super-learner nuisances (in-sample and cross-fitted)
  oracle_diagnostic.R         estimator-free overlap/single-treatment diagnostic
  make_granularity_fig.R      granularity figure from the summary CSVs
  deps.R, install_deps.R      dependency map + one-time installer
  arc_runs/R_regmode/
    run.R                     per-task worker (one cell x chunk)
    aggregate.R               pool the run -> regmode_summary.csv + fig_sim_arc.pdf
    aggregate_cf.R            pool the cross-fit run -> crossfit_summary.csv + fig_crossfit.pdf
data-raw/prepare_rhc.R      download + prepare the RHC cohort (data not redistributed)
make_figures.R              regenerate every figure from the committed CSVs
cluster/                    example SLURM scripts for the full run (set your allocation)
output/results/             CANONICAL committed results (see below)
```

`output/results/` is the one git-tracked results tree:

| File | Content |
|---|---|
| `regmode_summary.csv` | the 24-cell × 10-arm main + granularity results (bias, SD, RMSE, coverage, MCSE) |
| `crossfit_summary.csv` | the cross-fitting comparison (in-sample vs out-of-fold, three cells) |
| `oracle_diagnostic.csv` | the estimator-free overlap floor and single-treatment mass by resolution |
| `fig_sim_arc.pdf`, `fig_granularity.pdf`, `fig_oracle.pdf`, `fig_crossfit.pdf` | the figures |

## Reproduce the figures (fast, local)

From a clean checkout, regenerate every figure from the committed summary CSVs:

```sh
Rscript make_figures.R
```

`fig_oracle.pdf` additionally needs the cohort; build it first (downloads RHC from its
public source, redistributes nothing):

```sh
Rscript data-raw/prepare_rhc.R    # -> data/rhc.rds (5,735 patients)
Rscript make_figures.R            # now also writes fig_oracle.pdf
```

## Reproduce the results from scratch (cluster)

The full simulation (1,000 replicates × 24 cells, super-learner nuisances) is a
compute job. On a SLURM cluster, from the repo root:

The `cluster/` scripts set **no** `--account`; supply your cluster allocation on the
`sbatch` command line.

```sh
Rscript engine/install_deps.R                 # once, installs the SL library packages
Rscript data-raw/prepare_rhc.R                # -> data/rhc.rds
sbatch --account=<your-allocation> --export=ALL,REGMODE_SCEN=main   --array=1-16 cluster/job.slurm
sbatch --account=<your-allocation> --export=ALL,REGMODE_SCEN=coarse --array=1-8  cluster/job.slurm
Rscript engine/arc_runs/R_regmode/aggregate.R # pools output/sim -> regmode_summary.csv
```

The cross-fit arm is the same engine with `REGMODE_SCEN=cf`, aggregated by
`aggregate_cf.R`. Each script reads code from `engine/`, data from `data/`, and writes
under `output/` via the environment
variables set in `cluster/job.slurm` (`REGMODE_ENGINE`, `REGMODE_DATA`, `REGMODE_OUT`,
`REGMODE_RESULTS`, `REGMODE_SCEN`, `REGMODE_SL_LIB`, `REGMODE_SL_V`).

## Earlier preprint only — code and paper elements

| Paper element | Source |
|---|---|
| Figure 1 (headline: coverage / RMSE / gbound) | `regmode_summary.csv` → `make_figures.R` (`fig_sim_arc.pdf`) |
| Figure 2 (granularity) | `regmode_summary.csv` + `oracle_diagnostic.csv` → `engine/make_granularity_fig.R` (`fig_granularity.pdf`) |
| Figure 3 (cross-fitting) | `crossfit_summary.csv` → `make_figures.R` (`fig_crossfit.pdf`) |
| Table 3 (headline results, Panels A–C) | `regmode_summary.csv` + `crossfit_summary.csv` |
| Web Table S2 (complete cell × estimator table) | `regmode_summary.csv` (all 24 cells × 10 arms) |
| Web Figure S1 (oracle diagnostic) | `oracle_diagnostic.csv` → `engine/oracle_diagnostic.R` (`fig_oracle.pdf`) |

The two ten-arm estimator families are: **Unadjusted, g-computation, Subclassification,
IPW, AIPW** (logistic nuisances), **AIPW-SL, TMLE** (super-learner nuisances), and the
diagnostics **TMLE-glm, TMLE-gb.01, TMLE-gb.10**; the cross-fit run adds **AIPW-cf**
(cross-fit AIPW / DML) and **TMLE-cf** (CV-TMLE).

## Data

The RHC cohort is the publicly available Connors et al. cohort, distributed for teaching
by the Vanderbilt Department of Biostatistics (<https://hbiostat.org/data>) and obtained
with `Hmisc::getHdata(rhc)`. It is **not redistributed** in this repository.

## Environment

Run under R 4.4.0. The super-learner library is
`SL.mean, SL.glm, SL.glmnet, SL.earth, SL.ranger, tmle.SL.dbarts2` at 5-fold stratified
cross-validation (`engine/deps.R` maps each learner to its package; `install_deps.R`
installs them). Super-learner results are learner-version-sensitive; pin the versions
above for exact reproduction.

## License

MIT (see `LICENSE`). If you use this code, please cite the paper (`CITATION.cff`).
