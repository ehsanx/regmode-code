#!/usr/bin/env Rscript
# OPTIONAL cohort path. Deterministic calculations from the fixed source cohort and the study
# generator (engine/regular_plasmode.R, unmodified). Writes AGGREGATES ONLY: no patient row,
# covariate value or per-patient fitted value leaves this script.
#
#   Rscript revision/R/05_design_calculations.R --cohort <path/to/rhc.rds> \
#       [--engine engine] [--in revision/inputs] [--out revision/inputs/design] [--n-overlap 200]
#
# Outputs (CSV): design_truths, design_cohort, design_clipping, design_limits, design_support,
#   design_replicate_example, design_duplicates, design_package_convention, design_propensity_hist

source(file.path(Sys.getenv("REVISION_DIR", "revision"), "R", "00_common.R"))
opt <- parse_args(list(cohort = NA, engine = file.path(dirname(revision_dir()), "engine"),
                       `in` = file.path(revision_dir(), "inputs"),
                       out = file.path(revision_dir(), "inputs", "design"), n_overlap = "200"))
if (is.na(opt$cohort)) stop("give --cohort <path to rhc.rds> (see data-raw/prepare_rhc.R)", call. = FALSE)
ensure_dir(opt$out)
source(file.path(opt$engine, "regular_plasmode.R"))
source(file.path(revision_dir(), "R", "engine_ids.R"))
.strat_folds <- function(strat, V) {              # verbatim from engine/sl_nuisance.R
  fid <- integer(length(strat))
  for (lev in unique(strat)) {
    i <- which(strat == lev)
    fid[i] <- rep_len(seq_len(V), length(i))[sample.int(length(i))]
  }
  fid
}

obj <- readRDS(opt$cohort); rhc <- obj$data; vars <- obj$vars
n <- nrow(rhc); A <- as.numeric(rhc$swang1); Ysrc <- as.numeric(rhc$death)
cells <- read.csv(file.path(opt$`in`, "cells.csv"), stringsAsFactors = FALSE)
cells$coarsen_K[is.na(cells$coarsen_K)] <- Inf
En <- function(x) mean(x)
varn <- function(x) mean((x - mean(x))^2)          # finite-support variance, divisor n
expit <- stats::plogis; logit <- stats::qlogis
ANALYST_LO <- 0.01; ANALYST_HI <- 0.99             # clip() defaults in engine/estimators.R::fit_nuis

gens <- list()
gen_for <- function(outcome, eta = 1, K = Inf) {
  key <- paste(outcome, eta, K)
  if (is.null(gens[[key]]))
    gens[[key]] <<- build_cell_generator(list(outcome = outcome, eta = eta, coarsen_K = K), rhc, vars)
  gens[[key]]
}
check_engine_ids(gen_for("correct"))

# ---- 1. design truths, marginal risks, calibration --------------------------------------------
tr <- do.call(rbind, lapply(seq_len(nrow(cells)), function(i) {
  cl <- cells[i, ]; gen <- gen_for(cl$outcome, cl$eta, cl$coarsen_K)
  ix <- seq_len(n); q1 <- expit(gen$lp(1, ix)); q0 <- expit(gen$lp(0, ix))
  m1 <- En(q1); m0 <- En(q0)
  gd <- if (cl$mech == "GT") pmin(pmax(gen$ps, cl$delta), 1 - cl$delta) else A
  data.frame(cell_id = cl$cell_id, mech = cl$mech, delta = cl$delta, outcome = cl$outcome, eta = cl$eta,
             coarsen_K = cl$coarsen_K, truth_recomputed = gen$truth_RD, truth_archive = cl$truth,
             abs_diff = abs(gen$truth_RD - cl$truth), risk_treated_m1 = m1, risk_control_m0 = m0,
             marginal_log_or = logit(m1) - logit(m0), marginal_rr = m1 / m0,
             injected_log_or = gen$truth_condOR,
             event_rate_source_treatment = En(A * q1 + (1 - A) * q0),
             event_rate_design_law = En(gd * q1 + (1 - gd) * q0),
             treated_fraction_design_law = En(gd), stringsAsFactors = FALSE)
}))
write_csv_plain(tr, file.path(opt$out, "design_truths.csv"))

# ---- 2. cohort aggregates ------------------------------------------------------------------------
g0 <- gen_for("correct"); ps <- g0$ps
Zraw <- model.matrix(reformulate(vars), data = rhc)[, -1, drop = FALSE]
src_fit <- glm.fit(cbind(1, A, g0$Z), Ysrc, family = binomial())
coh <- data.frame(
  quantity = c("n", "n_covariates", "n_design_columns", "n_distinct_covariate_profiles",
               "treated_fraction", "source_outcome_risk", "source_outcome_risk_treated",
               "source_outcome_risk_control", "source_fitted_conditional_log_or_treatment",
               "propensity_min", "propensity_q01", "propensity_q05", "propensity_median",
               "propensity_q95", "propensity_q99", "propensity_max",
               "prob_copies_share_treatment_GT05", "prob_copies_share_treatment_GT_unclipped",
               "n_treated", "n_source_outcome_events",
               "propensity_coef_std_meanbp1", "cor_fitted_propensity_std_meanbp1",
               "mean_std_meanbp1_fitted_propensity_below_005",
               "propensity_design_columns", "propensity_design_rank"),
  value = c(n, length(vars), ncol(g0$Z), nrow(unique(Zraw)), En(A), En(Ysrc), mean(Ysrc[A == 1]),
            mean(Ysrc[A == 0]), unname(src_fit$coefficients[2]), min(ps),
            unname(quantile(ps, c(0.01, 0.05, 0.5, 0.95, 0.99))), max(ps),
            { g <- pmin(pmax(ps, 0.05), 0.95); En(g^2 + (1 - g)^2) }, En(ps^2 + (1 - ps)^2),
            sum(A), sum(Ysrc),
            unname(glm.fit(cbind(1, g0$Z), A, family = binomial())$coefficients[1 + match("meanbp1", colnames(g0$Z))]),
            stats::cor(ps, g0$Z[, "meanbp1"]), mean(g0$Z[ps < 0.05, "meanbp1"]),
            ncol(g0$Z) + 1L, qr(cbind(1, g0$Z))$rank),
  stringsAsFactors = FALSE)
nonlinear <- gen_for("wrong")
index <- seq_len(n)
coh <- rbind(coh, data.frame(
  quantity = c("outcome_design_rank", "nonlinear_negative_effect"),
  value = c(qr(cbind(1, A, g0$Z))$rank,
            sum(nonlinear$lp(1, index) < nonlinear$lp(0, index)))))
write_csv_plain(coh, file.path(opt$out, "design_cohort.csv"))

br <- seq(0, 1, by = 0.02)
hist_tab <- data.frame(bin_lower = head(br, -1), bin_upper = br[-1],
                       count = as.integer(table(cut(ps, br, include.lowest = TRUE))))
write_csv_plain(hist_tab, file.path(opt$out, "design_propensity_hist.csv"))

# ---- 3. large-sample limits of the parametric estimators under a design law -----------------------
# The design law puts mass 1/n on each source profile, treats with probability gA[i]
# (gA = clipped fitted propensity under GT; gA = the patient's own 0/1 treatment under ST),
# and draws Y ~ Bernoulli(q_a). The analyst's main-effects logistic fits converge to the
# solutions of the corresponding population score equations, computed here exactly.
limits <- function(gen, gA) {
  ix <- seq_len(n); q1 <- expit(gen$lp(1, ix)); q0 <- expit(gen$lp(0, ix)); psi <- En(q1 - q0)
  Xg <- cbind(1, gen$Z)
  bg <- suppressWarnings(glm.fit(Xg, gA, family = quasibinomial(), control = glm.control(epsilon = 1e-12, maxit = 200)))$coefficients
  h_raw <- as.vector(expit(Xg %*% bg)); h <- pmin(pmax(h_raw, ANALYST_LO), ANALYST_HI)
  Xs <- rbind(cbind(1, 1, gen$Z), cbind(1, 0, gen$Z)); ys <- c(q1, q0); ws <- c(gA, 1 - gA); keep <- ws > 0
  bq <- suppressWarnings(glm.fit(Xs[keep, , drop = FALSE], ys[keep], weights = ws[keep], family = quasibinomial(),
                                 control = glm.control(epsilon = 1e-12, maxit = 200)))$coefficients
  q1w <- as.vector(expit(cbind(1, 1, gen$Z) %*% bq)); q0w <- as.vector(expit(cbind(1, 0, gen$Z) %*% bq))
  ipw <- En(gA / h * q1) / En(gA / h) - En((1 - gA) / (1 - h) * q0) / En((1 - gA) / (1 - h))
  aipw <- En(gA * (q1 - q1w) / h + q1w) - En((1 - gA) * (q0 - q0w) / (1 - h) + q0w)
  list(psi = psi, q1 = q1, q0 = q0, h = h, h_raw = h_raw,
       unadj = En(gA * q1) / En(gA) - En((1 - gA) * q0) / En(1 - gA) - psi,
       gcomp = En(q1w - q0w) - psi, ipw = ipw - psi, aipw = aipw - psi)
}

# ---- 4. clipping sweep: generated treatment, fixed covariates and outcome surface ------------------
floors <- c(0, 0.01, 0.02, 0.05, 0.10, 0.20)
clip_rows <- list()
for (oc in c("correct", "wrong")) {
  gen <- gen_for(oc)
  for (d in floors) {
    gd <- if (d == 0) gen$ps else pmin(pmax(gen$ps, d), 1 - d)
    L <- limits(gen, gd)
    V <- En(L$q1 * (1 - L$q1) / gd + L$q0 * (1 - L$q0) / (1 - gd)) + varn(L$q1 - L$q0)
    w <- gd; ww <- 1 / gd; w0 <- 1 / (1 - gd)
    # Arm-by-arm form of the IPW limit: each arm's limit is an average of q_a over the cohort with
    # weights proportional to r_a = (generating propensity of arm a) / (working propensity of arm a).
    r1 <- gd / L$h; r0 <- (1 - gd) / (1 - L$h)
    low <- gen$ps < d; high <- gen$ps > 1 - d
    mean_or_na <- function(x, s) if (any(s)) mean(x[s]) else NA_real_
    arm <- data.frame(
      ipw_arm1_error = En(r1 * L$q1) / En(r1) - En(L$q1), ipw_arm0_error = En(r0 * L$q0) / En(r0) - En(L$q0),
      ratio1_max = max(r1), ratio1_min = min(r1), ratio0_max = max(r0), ratio0_min = min(r0),
      n_below_floor = sum(low), n_above_ceiling = sum(high),
      ratio1_mean_below_floor = mean_or_na(r1, low), working_ps_mean_below_floor = mean_or_na(L$h, low),
      fitted_ps_mean_below_floor = mean_or_na(gen$ps, low),
      q1_mean_below_floor = mean_or_na(L$q1, low), q0_mean_below_floor = mean_or_na(L$q0, low),
      q1_mean_all = En(L$q1), q0_mean_all = En(L$q0),
      share_ratio1_above_1p25 = mean(r1 > 1.25), share_ratio1_below_0p8 = mean(r1 < 0.8),
      # rank of the propensity design matrix among the patients the floor does not move, and the
      # range of r1 among them (a sufficient condition for g_delta not to be of logistic form)
      unmoved_design_rank = qr(cbind(1, gen$Z)[!(low | high), , drop = FALSE])$rank,
      ratio1_max_unmoved = max(r1[!(low | high)]), ratio1_min_unmoved = min(r1[!(low | high)]),
      n_working_ps_at_analyst_bounds = sum(L$h_raw <= ANALYST_LO | L$h_raw >= ANALYST_HI))
    clip_rows[[length(clip_rows) + 1L]] <- data.frame(
      outcome = oc, floor = d, truth = L$psi,
      rows_below_floor = mean(gen$ps < d), rows_above_ceiling = mean(gen$ps > 1 - d),
      rows_touched = mean(gen$ps < d | gen$ps > 1 - d),
      tv_from_unclipped = En(abs(gd - gen$ps)), max_abs_shift = max(abs(gd - gen$ps)),
      efficiency_bound_V = V, reference_se = sqrt(V / n),
      expected_ess_fraction = (En(gd * ww + (1 - gd) * w0))^2 / En(gd * ww^2 + (1 - gd) * w0^2),
      event_rate = En(gd * L$q1 + (1 - gd) * L$q0), treated_fraction = En(gd),
      working_ps_rows_at_analyst_bounds = mean(L$h_raw < ANALYST_LO | L$h_raw > ANALYST_HI),
      working_ps_max_abs_error = max(abs(L$h - gd)), working_ps_mean_abs_error = En(abs(L$h - gd)),
      limit_bias_unadj = L$unadj, limit_bias_gcomp = L$gcomp, limit_bias_ipw = L$ipw, limit_bias_aipw = L$aipw,
      arm, stringsAsFactors = FALSE)
    stopifnot(abs((arm$ipw_arm1_error - arm$ipw_arm0_error) - L$ipw) < 1e-12)
  }
}
clipping <- do.call(rbind, clip_rows)
write_csv_plain(clipping, file.path(opt$out, "design_clipping.csv"))

# ---- 5. limits for every full-resolution main cell (sampled and generated treatment) ---------------
lim_rows <- list()
for (i in which(cells$experiment == "main" & is.infinite(cells$coarsen_K))) {
  cl <- cells[i, ]; gen <- gen_for(cl$outcome, cl$eta)
  gA <- if (cl$mech == "ST") gen$A else pmin(pmax(gen$ps, cl$delta), 1 - cl$delta)
  L <- limits(gen, gA)
  lim_rows[[length(lim_rows) + 1L]] <- data.frame(
    cell_id = cl$cell_id, mech = cl$mech, delta = cl$delta, outcome = cl$outcome, eta = cl$eta,
    key = c("unadj", "gcomp", "ipw", "aipw"), limit_bias = c(L$unadj, L$gcomp, L$ipw, L$aipw),
    stringsAsFactors = FALSE)
}
write_csv_plain(do.call(rbind, lim_rows), file.path(opt$out, "design_limits.csv"))

# ---- 6. support under sampled treatment: single-treatment mass and identification bounds ----------
# Unrestricted binary outcome regression; covariate law and observed-arm outcome means fixed.
# A profile (or stratum) carrying one treatment leaves one arm mean free in [0,1].
support_one <- function(K, oc = "correct") {
  gen <- gen_for(oc, 1, K); ix <- seq_len(n)
  q1 <- expit(gen$lp(1, ix)); q0 <- expit(gen$lp(0, ix))
  strat <- if (is.finite(K)) as.integer(factor(apply(gen$Z, 1, paste, collapse = "|"))) else
    as.integer(factor(apply(Zraw, 1, paste, collapse = "|")))
  gs <- ave(A, strat)                                   # treated fraction of the row's profile/stratum
  only1 <- gs == 1; only0 <- gs == 0; both <- !only1 & !only0
  lower <- En(ifelse(both, q1 - q0, ifelse(only1, q1 - 1, -q0)))
  width <- mean(only1 | only0)
  data.frame(outcome = oc, K = K, n_profiles = length(unique(strat)),
             n_single_treatment_profiles = length(unique(strat[only1 | only0])),
             single_treatment_mass = width, treated_only_mass = mean(only1), control_only_mass = mean(only0),
             overlap_floor = min(pmin(gs, 1 - gs)), truth = gen$truth_RD,
             id_lower = lower, id_upper = lower + width, id_width = width, stringsAsFactors = FALSE)
}
support <- do.call(rbind, c(lapply(c(6, 11, 23, 45, Inf), support_one),
                            lapply(c(Inf), support_one, oc = "wrong")))
write_csv_plain(support, file.path(opt$out, "design_support.csv"))

# ---- 7. one complete replicate of each design, in aggregates ---------------------------------------
rep_example <- function(cell_id, dataset = 1L) {
  cl <- cells[cells$cell_id == cell_id, ]; gen <- gen_for(cl$outcome, cl$eta, cl$coarsen_K)
  ci <- as.integer(sub("^c", "", cell_id)); seed <- 100000000L * ci + 1000000L * 1L + dataset
  set.seed(seed); d <- draw_plasmode_with_ids(gen, cl$mech, cl$delta)
  mult <- tabulate(d$id, n); per_id_trt <- tapply(d$a, d$id, function(v) length(unique(v)))
  data.frame(cell_id = cell_id, mech = cl$mech, dataset = dataset, seed_data = seed, rows = length(d$y),
             distinct_source_patients = sum(mult > 0), source_patients_not_drawn = sum(mult == 0),
             rows_whose_patient_drawn_more_than_once = sum(mult[d$id] > 1),
             max_copies_of_one_patient = max(mult),
             patients_with_copies_in_both_arms = sum(per_id_trt > 1),
             treated_rows = sum(d$a), deaths = sum(d$y),
             risk_treated = mean(d$y[d$a == 1]), risk_control = mean(d$y[d$a == 0]),
             unadjusted_rd = mean(d$y[d$a == 1]) - mean(d$y[d$a == 0]), truth = gen$truth_RD,
             stringsAsFactors = FALSE)
}
write_csv_plain(rbind(rep_example("c01"), rep_example("c05")), file.path(opt$out, "design_replicate_example.csv"))

# ---- 8. repeated source patients across an ordinary stratified five-fold split ---------------------
R <- as.integer(opt$n_overlap); V <- 5L
ov <- do.call(rbind, lapply(c("c01", "c05"), function(cell_id) {
  cl <- cells[cells$cell_id == cell_id, ]; gen <- gen_for(cl$outcome, cl$eta); ci <- as.integer(sub("^c", "", cell_id))
  res <- t(vapply(seq_len(R), function(j) {
    chunk <- (j - 1L) %/% 20L + 1L; rp <- (j - 1L) %% 20L + 1L
    set.seed(100000000L * ci + 1000000L * chunk + rp)
    d <- draw_plasmode_with_ids(gen, cl$mech, cl$delta)
    mult <- tabulate(d$id, n)
    set.seed(700000000L + j)                      # fold draw for this diagnostic only
    fa <- .strat_folds(d$a, V); fy <- .strat_folds(d$y, V)
    seen <- function(f) mean(vapply(seq_len(V), function(v) mean(d$id[f == v] %in% d$id[f != v]), 0))
    agree <- function(f) {                         # held-out rows with a training copy carrying the same treatment
      mean(vapply(seq_len(V), function(v) {
        te <- which(f == v); tr <- which(f != v)
        key_tr <- unique(paste(d$id[tr], d$a[tr]))
        mean(paste(d$id[te], d$a[te]) %in% key_tr)
      }, 0))
    }
    c(dup_any = mean(mult[d$id] > 1), seen_trt_folds = seen(fa), seen_out_folds = seen(fy),
      same_trt_copy_in_training = agree(fa))
  }, numeric(4)))
  data.frame(cell_id = cell_id, mech = cl$mech, datasets = R, V = V,
             quantity = colnames(res), mean = colMeans(res), sd = apply(res, 2, sd),
             min = apply(res, 2, min), max = apply(res, 2, max), stringsAsFactors = FALSE)
}))
ov <- rbind(ov, data.frame(cell_id = "analytic", mech = NA, datasets = NA, V = V,
  quantity = c("dup_any_expected", "seen_in_training_expected_4588_draws"),
  mean = c(1 - (1 - 1 / n)^(n - 1), 1 - (1 - 1 / n)^4588), sd = NA, min = NA, max = NA, stringsAsFactors = FALSE))
rownames(ov) <- NULL
write_csv_plain(ov, file.path(opt$out, "design_duplicates.csv"))

# ---- 9. the reusable package's intercept convention (calibrates under the generated propensity) ----
pkg_rows <- list()
for (oc in c("correct", "wrong")) {
  gen <- gen_for(oc); ix <- seq_len(n)
  lin1 <- gen$lp(1, ix); lin0 <- gen$lp(0, ix)        # include the study intercept a0
  for (d in c(0.01, 0.02, 0.05, 0.10, 0.20)) {
    gb <- pmin(pmax(gen$ps, d), 1 - d)
    shift <- uniroot(function(s) En(gb * expit(lin1 + s) + (1 - gb) * expit(lin0 + s)) - 0.5, c(-5, 5), tol = 1e-12)$root
    pkg_rows[[length(pkg_rows) + 1L]] <- data.frame(
      outcome = oc, floor = d, truth_study_engine = gen$truth_RD,
      truth_package_convention = En(expit(lin1 + shift) - expit(lin0 + shift)),
      intercept_shift = shift, stringsAsFactors = FALSE)
  }
}
write_csv_plain(do.call(rbind, pkg_rows), file.path(opt$out, "design_package_convention.csv"))

cat("truth max |recomputed - archive| =", format(max(tr$abs_diff), digits = 3), "\n")
print(format(tr[tr$cell_id %in% c("c01", "c02"), c("cell_id", "truth_recomputed", "risk_treated_m1", "risk_control_m0",
                                                  "marginal_log_or", "event_rate_source_treatment")], digits = 6), row.names = FALSE)
print(format(clipping[c("outcome", "floor", "rows_touched", "tv_from_unclipped", "efficiency_bound_V",
                        "limit_bias_ipw", "limit_bias_gcomp", "limit_bias_aipw", "event_rate")], digits = 4), row.names = FALSE)
print(format(support, digits = 5), row.names = FALSE)
print(coh, row.names = FALSE)
print(format(ov, digits = 4), row.names = FALSE)
cat("wrote design calculations (aggregates only) to", opt$out, "\n")
