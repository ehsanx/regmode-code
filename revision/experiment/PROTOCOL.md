# Patient-grouped fold experiment: protocol

**Status: specified and frozen on 2026-12-09, before any run. Not run.** No result of this
experiment is reported in the paper. A `--smoke` run of the code (one dataset per design, reduced
learner library) exists only to check that the code path executes and that its fold assertions
hold; its numbers are not results, and `grouped_fold_summary.R` refuses to summarize them.

Changes to this file after the first full-library dataset has been fitted must be listed, with
their date and reason, in a section "Amendments" at the end.

## 1. Question

In the sampled-treatment design at full covariate resolution, nominal 95% intervals from TMLE and
AIPW with out-of-fold super learner predictions covered the design truth in 50.0% and 80.2% of 500
datasets, with reported standard errors 0.38 and 0.70 times the empirical standard deviation. The
folds of that run were formed over rows. A dataset is drawn with replacement, so about 55% of
held-out rows have a copy of their source patient among the training rows, and under sampled
treatment that copy always carries the same treatment.

**Does forming every fold over source patients, so that no prediction is made for a patient whose
copy was in the training rows, change the coverage of these intervals, and is the change specific
to sampled treatment?**

The experiment does not test identification. Under sampled treatment the unobserved treatment arms
stay unobserved whatever the folds are, and the width of the identification interval is unchanged.

## 2. Designs and datasets

| | Case | Control |
|---|---|---|
| Treatment assignment | sampled | generated, propensity floor 0.05 |
| Outcome model | additive | additive |
| Covariates | all 50 (65 columns) | all 50 (65 columns) |
| Archived cell | `cf_ST_fine` | `cf_GT05_fine` |
| Design truth | 0.130463 | 0.130463 |

Both designs use the same outcome model, calibrated intercept and design truth. For each design the
500 datasets are those of the archived out-of-fold run, regenerated from their seeds (data seed
`1e8 * cell + 1e6 * chunk + j`; cell 1 for the case and 2 for the control; chunks 1 to 16 with 32
datasets each, 20 in the last). The generator used by the runner returns the source-patient index
of every row and is asserted to reproduce the study generator's datasets exactly
(`revision/R/engine_ids.R::check_engine_ids`). The index is used for fold assignment and
diagnostics only and is never written to disk. Every resampled row is kept, with its own outcome.

## 3. Arms

All arms are fitted to the same datasets and scored against the same design truth.

| Arm | Outer folds (5) | Inner super learner folds (5) | Lasso penalty folds (10) | Fit seed |
|---|---|---|---|---|
| **A** archived procedure | rows; one partition for the outcome regression (stratified on Y), another for the propensity (stratified on A) | rows, stratified on the response | rows | data seed + 500000 (archived) |
| **B** common row-wise folds | rows; one partition for both nuisances, stratified on the four (A, Y) cells | as A | as A | data seed + 600000 |
| **C** common patient-grouped folds | patients; one partition for both nuisances; patients stratified by the most frequent (A, Y) cell among their copies | patients; stratified by the most frequent value of the response among their copies | patients | data seed + 700000 |

- Arm A calls the study engine's own functions, in the order of the archived run, so that it
  reproduces the archived estimates up to differences between software versions. The comparison
  with the archived records is reported for every dataset (largest absolute difference in
  estimate and standard error, and the number of datasets that agree to 1e-8).
- In arm C a patient's copies are never split between training and validation rows at any of the
  three levels. The runner stops with an error if a source patient appears on both sides of an
  outer or inner fold, and asserts that the realized share of held-out rows with a training copy
  is zero.
- Held fixed across arms: the six learners and their settings (`SL.mean`, `SL.glm`, `SL.glmnet`,
  `SL.earth`, `SL.ranger`, `tmle.SL.dbarts2`), the non-negative log-likelihood meta-learner, the
  propensity bounds (0.025 and 0.975), the TMLE targeting step (`tmle::tmle` with supplied
  predictions), the variance formula (sample variance of the estimated influence function over
  rows, divided by the number of rows), the interval (estimate plus or minus 1.96 standard errors),
  and the scoring.
- Every loss, weight and variance is computed over rows. No analysis gives each patient equal
  weight.

## 4. Outcomes

Primary: coverage of the nominal 95% interval for TMLE and for AIPW.

Secondary, for each arm and design: bias, empirical standard deviation, root mean square of the
reported standard errors divided by the empirical standard deviation, and the numbers of intervals
lying entirely below and entirely above the design truth.

Diagnostics recorded for every dataset and arm (aggregates over rows; no row-level data is kept):
share of held-out rows with a copy of their source patient in the training rows; rows per fold and
the range across folds of the treated and event fractions; number of distinct patients in the
training rows; held-out log loss and Brier score of the propensity predictions; held-out log loss of
the outcome predictions; mean predicted probability of the treatment actually received; smallest
and largest propensity prediction and the shares below 0.01 and 0.025 and above 0.975 and 0.99; the
ensemble weights of the random forest, BART and logistic regression in each nuisance; and the two
fluctuation coefficients of the TMLE targeting step.

## 5. Analysis

The unit is the simulated dataset. The denominator for coverage is the number of datasets in which
the estimator returned a finite estimate and standard error in **both** arms of a contrast; the
number of datasets dropped is reported. No dataset is re-run or replaced.

Contrasts, for each estimator:

1. **C minus B within each design** (primary): the mean over datasets of the difference in the
   coverage indicators, with Monte Carlo standard error equal to the standard deviation of the
   differences divided by the square root of the number of datasets. This is the effect of
   grouping all folds by patient, holding the fold convention otherwise fixed.
2. **B minus A within each design**: the effect of using one outer partition for both nuisances.
3. **C minus A within each design**: the total change from the archived procedure.
4. **Interaction**: (C minus B under sampled treatment) minus (C minus B under generated
   treatment). The two designs use different seeds, so the standard error is the square root of
   the sum of the two squared standard errors.

The same contrasts are reported for the ratio of reported to empirical standard error (with a
delta-method standard error) and for the diagnostics.

**Precision.** With 500 datasets a coverage near 50% has a Monte Carlo standard error of 2.2
percentage points; the paired standard error of a contrast is computed from the data.

**Smallest difference of practical interest** (default chosen by the analyst who wrote this
protocol; to be confirmed or changed by the author before the first run): **10 percentage points
of coverage** for contrast 1 under sampled treatment. A change smaller than 5 points will be
described as little or no change. Coverage near 95% in arm C would not by itself show that grouped
folds make the interval valid: the statement would be that this procedure, at this generator,
covered at that rate.

**Completeness rule.** Results are reported only when all 500 datasets of both designs have been
attempted in all three arms. `grouped_fold_summary.R` prints nothing but a status line for a smoke
run or an incomplete run.

## 6. Interpretation, fixed in advance

| Result | What the paper may say |
|---|---|
| Large recovery under sampled treatment (contrast 1 at least 10 points) and little change under generated treatment | Coverage in the sampled-treatment benchmark is sensitive to whether resampled copies of a patient cross folds. Report the size of the paired change. Grouping does not restore identification. |
| Little change in either design | The sampled-treatment shortfall does not depend on copies crossing folds, within the reported uncertainty. Do not attribute the shortfall to the fold convention. |
| Partial recovery, or a comparable change under generated treatment | Report both changes and the interaction. A comparable change under generated treatment points to a general effect of grouping on nuisance estimation, not to recognition of retained treatments. An arm with grouped outer and row-wise inner folds would be the next step. |

An improvement in coverage shows that the procedure is sensitive to the grouping rule. Evidence
that the mechanism is recognition of always-treated or never-treated profiles requires, in
addition, that the held-out propensity loss and the share of extreme propensity predictions change
with grouping, more under sampled than under generated treatment.

## 7. Cost and how to run

One dataset of arm A took about 2,170 core-seconds in the archived run (in-sample fit plus
out-of-fold fits, six learners). Arms B and C each need the five out-of-fold fits. The full
experiment, 2 designs by 500 datasets by 3 arms, is estimated at 1,000 to 1,300 core-hours. It has
not been run: it needs a computing cluster, and this version of the paper was prepared without
one.

```
# one chunk of one design (32 datasets); 16 chunks per design
Rscript revision/experiment/grouped_fold_runner.R --cohort data/rhc.rds --design ST --chunk 1
Rscript revision/experiment/grouped_fold_runner.R --cohort data/rhc.rds --design GT --chunk 1
# after all 32 chunk files exist
Rscript revision/experiment/grouped_fold_summary.R
```

The cohort file is built by `data-raw/prepare_rhc.R` and is not redistributed. Output files contain
estimates, standard errors and the diagnostics of section 4 for each dataset and arm; they contain
no covariates, treatments, outcomes or patient indices.

## 8. What this experiment cannot show

- Whether an interval is valid for the scored risk difference under sampled treatment in general:
  the simulated-data law does not determine that quantity (Proposition 1 of the paper).
- Anything about nonlinear outcome models, other covariate resolutions, sampling without
  replacement, or other cohorts.
- The separate contributions of the outer, inner and penalty-selection folds: arm C groups all
  three.

## Amendments

None.
