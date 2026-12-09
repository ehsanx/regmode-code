#!/usr/bin/env Rscript
# Patient-grouped fold experiment: runner for one chunk of one design.
#
# STATUS: specified, not run for the paper. See revision/experiment/PROTOCOL.md, which is frozen
# and takes precedence over any comment here. A `--smoke` run is a technical check of the code
# path only; its numbers are not results and the summary script refuses to report them as such.
#
#   Rscript revision/experiment/grouped_fold_runner.R --cohort <path/to/rhc.rds> \
#       --design ST|GT --chunk <1..16> [--arms A,B,C] [--first <n>] \
#       [--engine engine] [--out revision/experiment/output] [--smoke]
#
# Designs (additive outcome model, all covariates):
#   ST  sampled treatment                         archived cell cf_ST_fine    (cell index 1)
#   GT  generated treatment, propensity floor 0.05  archived cell cf_GT05_fine  (cell index 2)
# Datasets and seeds are those of the archived out-of-fold run: chunk c holds datasets
# j = 1..32 (20 in chunk 16), data seed = 1e8 * cell + 1e6 * c + j.
#
# Arms, fitted to the same datasets:
#   A  archived procedure, unchanged: engine::fit_sl_nuis() then engine::fit_sl_nuis_cf() under
#      the archived fit seed (data seed + 500000); separate row-wise outer partitions for the
#      outcome regression (stratified on Y) and the propensity (stratified on A).
#   B  one row-wise outer partition used for both nuisances, stratified on the (A, Y) cell;
#      inner folds as in A. Fit seed = data seed + 600000.
#   C  as B with every partition formed over source patients: all copies of a patient share an
#      outer fold, an inner super learner fold, and a fold of the lasso's penalty selection.
#      Fit seed = data seed + 700000.
# Learners, bounds, targeting, variance formula and scoring are identical in all arms, and every
# loss and variance is computed over rows (resampled draws), never over patients.
#
# Output: one RDS per design and chunk holding one row per dataset and arm (estimates, standard
# errors, fold and nuisance diagnostics). No covariates, treatments, outcomes or source indices
# are written.

source(file.path(Sys.getenv("REVISION_DIR", "revision"), "R", "00_common.R"))
opt <- parse_args(list(cohort = NA, design = NA, chunk = NA, arms = "A,B,C", first = NA,
                       engine = file.path(dirname(revision_dir()), "engine"),
                       out = file.path(revision_dir(), "experiment", "output"), smoke = FALSE))
if (is.na(opt$cohort)) stop("give --cohort <path to rhc.rds> (see data-raw/prepare_rhc.R)", call. = FALSE)
if (!opt$design %in% c("ST", "GT")) stop("--design must be ST or GT", call. = FALSE)
chunk_i <- as.integer(opt$chunk); if (is.na(chunk_i) || chunk_i < 1L || chunk_i > 16L) stop("--chunk must be 1..16", call. = FALSE)
arms <- strsplit(opt$arms, ",")[[1]]; stopifnot(all(arms %in% c("A", "B", "C")))
SMOKE <- isTRUE(opt$smoke)
ensure_dir(opt$out)

# ---- frozen design constants (PROTOCOL.md sections 2 to 4) -------------------------------------------
V_OUTER <- 5L; V_INNER <- 5L; V_LASSO <- 10L
FULL_LIBRARY <- "SL.mean,SL.glm,SL.glmnet,SL.earth,SL.ranger,tmle.SL.dbarts2"
SMOKE_LIBRARY <- "SL.mean,SL.glm,SL.glmnet"          # code-path check only
Sys.setenv(REGMODE_ENGINE = opt$engine, REGMODE_SL_LIB = if (SMOKE) SMOKE_LIBRARY else FULL_LIBRARY, REGMODE_SL_V = "5")
source(file.path(opt$engine, "regular_plasmode.R"))
source(file.path(opt$engine, "estimators.R"))        # also sources sl_nuisance.R
source(file.path(revision_dir(), "R", "engine_ids.R"))
stopifnot(identical(SL_V, V_INNER))
cell_index <- c(ST = 1L, GT = 2L)[[opt$design]]
cell <- list(mech = opt$design, delta = if (opt$design == "GT") 0.05 else NA_real_, outcome = "correct", eta = 1, coarsen_K = Inf)
n_in_chunk <- if (chunk_i < 16L) 32L else 20L
if (!is.na(opt$first)) n_in_chunk <- min(n_in_chunk, as.integer(opt$first))
seed0 <- 100000000L * cell_index + 1000000L * chunk_i

obj <- readRDS(opt$cohort); rhc <- obj$data; vars <- obj$vars
gen <- build_cell_generator(cell, rhc, vars)
check_engine_ids(gen)                                 # ID-returning generator == study generator

# ---- fold construction -----------------------------------------------------------------------------------
# Row-wise: within each stratum, a random balanced assignment to V folds (the engine's rule).
rowwise_folds <- function(strat, V) .strat_folds(strat, V)
# Patient-grouped: each patient (all copies) receives one fold. Patients are stratified by the
# most frequent stratum among their copies (ties: the smallest stratum label) and assigned by the
# same balanced random rule, so balance is as close to the row-wise rule as whole patients allow.
grouped_folds <- function(id, strat, V) {
  u <- unique(id); k <- match(id, u)
  lev <- sort(unique(strat))
  tab <- vapply(lev, function(l) tabulate(k[strat == l], nbins = length(u)), numeric(length(u)))
  if (is.null(dim(tab))) tab <- matrix(tab, ncol = length(lev))
  modal <- lev[max.col(tab, ties.method = "first")]
  .strat_folds(modal, V)[k]
}
valid_rows <- function(fid) { v <- lapply(sort(unique(fid)), function(f) which(fid == f)); names(v) <- NULL; v }
assert_disjoint_ids <- function(id, fid, what) {
  for (f in unique(fid)) if (length(intersect(id[fid == f], id[fid != f])))
    stop("patient appears on both sides of a ", what, " fold", call. = FALSE)
}

# The lasso wrapper of the library with its penalty-selection folds formed over patients.
SL.glmnet.grouped <- function(Y, X, newX, family, obsWeights, id, alpha = 1, nfolds = 10L, nlambda = 100, useMin = TRUE,
                              loss = "deviance", ...) {
  if (!is.matrix(X)) { X <- stats::model.matrix(~ -1 + ., X); newX <- stats::model.matrix(~ -1 + ., newX) }
  u <- unique(id); foldid <- (sample.int(length(u)) %% nfolds + 1L)[match(id, u)]
  fitCV <- glmnet::cv.glmnet(x = X, y = Y, weights = obsWeights, lambda = NULL, type.measure = loss, foldid = foldid,
                             family = family$family, alpha = alpha, nlambda = nlambda, ...)
  pred <- stats::predict(fitCV, newx = newX, type = "response", s = ifelse(useMin, "lambda.min", "lambda.1se"))
  fit <- list(object = fitCV, useMin = useMin); class(fit) <- "SL.glmnet"
  list(pred = pred, fit = fit)
}

# One super learner fit on training rows `tr`, predictions for rows `te`.
sl_fit_predict <- function(Y, X, tr, te, newX_list, id, grouped) {
  lib <- SL_LIB
  if (grouped) {
    lib[lib == "SL.glmnet"] <- "SL.glmnet.grouped"
    inner <- grouped_folds(id[tr], Y[tr], V_INNER); assert_disjoint_ids(id[tr], inner, "inner")
    cvc <- list(V = length(unique(inner)), validRows = valid_rows(inner))
    fit <- tryCatch(SuperLearner::SuperLearner(Y = Y[tr], X = X[tr, , drop = FALSE], family = stats::binomial(), SL.library = lib,
                                               method = "method.NNloglik", id = id[tr], cvControl = cvc), error = function(e) NULL)
  } else {
    fit <- tryCatch(SuperLearner::SuperLearner(Y = Y[tr], X = X[tr, , drop = FALSE], family = stats::binomial(), SL.library = lib,
                                               method = "method.NNloglik", cvControl = list(V = V_INNER, stratifyCV = TRUE)),
                    error = function(e) NULL)
  }
  if (is.null(fit) || all(fit$coef == 0)) return(NULL)
  list(pred = lapply(newX_list, function(nx) as.vector(stats::predict(fit, newdata = nx[te, , drop = FALSE])$pred)),
       coef = fit$coef)
}

# Out-of-fold nuisance predictions with one outer partition `fid` used for both nuisances.
fit_common_folds <- function(d, fid, grouped) {
  W <- .build_W(d); n <- length(d$y); Xq <- data.frame(A = d$a, W)
  Q1W <- Q0W <- g1W <- rep(NA_real_, n); wQ <- wG <- NULL
  for (v in sort(unique(fid))) {
    tr <- which(fid != v); te <- which(fid == v)
    q <- sl_fit_predict(d$y, Xq, tr, te, list(data.frame(A = 1, W), data.frame(A = 0, W)), d$id, grouped)
    if (!is.null(q)) { Q1W[te] <- q$pred[[1]]; Q0W[te] <- q$pred[[2]]; wQ <- rbind(wQ, q$coef) }
    g <- sl_fit_predict(d$a, W, tr, te, list(W), d$id, grouped)
    if (!is.null(g)) { g1W[te] <- g$pred[[1]]; wG <- rbind(wG, g$coef) }
  }
  list(W = W, Q1W = Q1W, Q0W = Q0W, g1W = g1W, Q_ok = !anyNA(c(Q1W, Q0W)), g_ok = !anyNA(g1W), cf = TRUE, V = length(unique(fid)),
       weights_Q = if (is.null(wQ)) NULL else colMeans(wQ), weights_g = if (is.null(wG)) NULL else colMeans(wG))
}

# ---- diagnostics (aggregates over rows; nothing row-level is kept) ----------------------------------
seen_in_training <- function(id, fid) mean(vapply(seq_along(id), function(i) id[i] %in% id[fid != fid[i]], logical(1)))
seen_fast <- function(id, fid) {                      # same quantity, vectorized over folds
  out <- logical(length(id))
  for (f in unique(fid)) out[fid == f] <- id[fid == f] %in% id[fid != f]
  mean(out)
}
logloss <- function(y, p) { p <- pmin(pmax(p, 1e-12), 1 - 1e-12); -mean(y * log(p) + (1 - y) * log(1 - p)) }
tmle_full <- function(d, s) {
  out <- tryCatch(tmle::tmle(Y = d$y, A = d$a, W = s$W, Q = cbind(s$Q0W, s$Q1W), g1W = s$g1W, family = "binomial", gbound = 0.025),
                  error = function(e) NULL)
  if (is.null(out)) return(c(est = NA_real_, se = NA_real_, eps_h0 = NA_real_, eps_h1 = NA_real_))
  eps <- out$epsilon; if (length(eps) < 2L) eps <- c(eps, NA_real_)
  c(est = out$estimates$ATE$psi, se = sqrt(out$estimates$ATE$var.psi), eps_h0 = unname(eps[1]), eps_h1 = unname(eps[2]))
}
describe <- function(d, s, fid_Q, fid_g, arm, j) {
  ok <- isTRUE(s$Q_ok) && isTRUE(s$g_ok)
  ai <- if (ok) est_aipw_cf(d, list(sl_cf = s)) else c(NA_real_, NA_real_)
  tm <- if (ok) tmle_full(d, s) else c(est = NA_real_, se = NA_real_, eps_h0 = NA_real_, eps_h1 = NA_real_)
  g <- s$g1W; qA <- ifelse(d$a == 1, s$Q1W, s$Q0W)
  wt <- function(w, nm) { v <- if (is.null(w)) NA_real_ else unname(w[grep(nm, names(w), fixed = TRUE)][1]); if (length(v)) v else NA_real_ }
  data.frame(
    design = opt$design, chunk = chunk_i, rep = j, dataset = (chunk_i - 1L) * 32L + j, seed_data = seed0 + j, arm = arm, smoke = SMOKE,
    truth = gen$truth_RD, est_aipw = ai[1], se_aipw = ai[2], est_tmle = tm[["est"]], se_tmle = tm[["se"]],
    tmle_epsilon_untreated = tm[["eps_h0"]], tmle_epsilon_treated = tm[["eps_h1"]],
    rows = length(d$y), distinct_patients = length(unique(d$id)),
    heldout_rows_with_training_copy_Q = seen_fast(d$id, fid_Q), heldout_rows_with_training_copy_g = seen_fast(d$id, fid_g),
    fold_rows_min = min(table(fid_g)), fold_rows_max = max(table(fid_g)),
    fold_treated_fraction_range = diff(range(tapply(d$a, fid_g, mean))), fold_event_fraction_range = diff(range(tapply(d$y, fid_Q, mean))),
    training_patients_mean = mean(vapply(unique(fid_g), function(f) length(unique(d$id[fid_g != f])), 0)),
    g_logloss = logloss(d$a, g), g_brier = mean((d$a - g)^2), q_logloss = logloss(d$y, qA),
    g_observed_arm_mean = mean(ifelse(d$a == 1, g, 1 - g)), g_min = min(g), g_max = max(g),
    g_share_below_0p025 = mean(g < 0.025), g_share_above_0p975 = mean(g > 0.975),
    g_share_below_0p01 = mean(g < 0.01), g_share_above_0p99 = mean(g > 0.99),
    weight_g_ranger = wt(s$weights_g, "ranger"), weight_g_dbarts = wt(s$weights_g, "dbarts"), weight_g_glm = wt(s$weights_g, "SL.glm_"),
    weight_Q_ranger = wt(s$weights_Q, "ranger"), weight_Q_dbarts = wt(s$weights_Q, "dbarts"), weight_Q_glm = wt(s$weights_Q, "SL.glm_"),
    stringsAsFactors = FALSE, row.names = NULL)
}

# ---- run -----------------------------------------------------------------------------------------------
rows <- list(); t0 <- proc.time()[["elapsed"]]
for (j in seq_len(n_in_chunk)) {
  set.seed(seed0 + j); d <- draw_plasmode_with_ids(gen, cell$mech, cell$delta)
  if ("A" %in% arms) {
    # Random-number calls in the order of engine/scenarios.R::run_cell (in-sample fit first), so that
    # the out-of-fold partitions and fits are those of the archived run.
    set.seed(seed0 + 500000L + j)
    if (!SMOKE) invisible(fit_sl_nuis(d))
    # fit_sl_nuis_cf() draws its two outer partitions first; repeating those draws under the same
    # generator state recovers them for the diagnostics without changing the fit.
    st <- .Random.seed; fq <- .strat_folds(d$y, V_OUTER); fg <- .strat_folds(d$a, V_OUTER); assign(".Random.seed", st, envir = globalenv())
    s <- fit_sl_nuis_cf(d)
    rows[[length(rows) + 1L]] <- describe(d, s, fq, fg, "A", j)
  }
  if ("B" %in% arms) {
    set.seed(seed0 + 600000L + j)
    fid <- rowwise_folds(interaction(d$a, d$y, drop = TRUE), V_OUTER)
    rows[[length(rows) + 1L]] <- describe(d, fit_common_folds(d, fid, grouped = FALSE), fid, fid, "B", j)
  }
  if ("C" %in% arms) {
    set.seed(seed0 + 700000L + j)
    fid <- grouped_folds(d$id, as.integer(interaction(d$a, d$y, drop = TRUE)), V_OUTER)
    assert_disjoint_ids(d$id, fid, "outer")
    s <- fit_common_folds(d, fid, grouped = TRUE)
    r <- describe(d, s, fid, fid, "C", j)
    stopifnot(r$heldout_rows_with_training_copy_Q == 0, r$heldout_rows_with_training_copy_g == 0)
    rows[[length(rows) + 1L]] <- r
  }
  cat(sprintf("[%s chunk %d] dataset %d of %d done (%.0f s elapsed)\n", opt$design, chunk_i, j, n_in_chunk, proc.time()[["elapsed"]] - t0))
}
res <- list(records = do.call(rbind, rows), design = opt$design, chunk = chunk_i, arms = arms, smoke = SMOKE,
            complete_chunk = is.na(opt$first) || as.integer(opt$first) >= if (chunk_i < 16L) 32L else 20L,
            library = SL_LIB, seed_rule = "data: 1e8*cell + 1e6*chunk + j; fits: +500000 (A), +600000 (B), +700000 (C)",
            elapsed_seconds = proc.time()[["elapsed"]] - t0, sessionInfo = utils::sessionInfo())
outfile <- file.path(opt$out, sprintf("%s%s_chunk%02d.rds", if (SMOKE) "SMOKE_" else "", opt$design, chunk_i))
saveRDS(res, outfile)
cat("wrote", outfile, "\n")
