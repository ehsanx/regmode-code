# ARC implementation of the paired protocol from revision/experiment at a5f7e48.
# Source after setting SMOKE. The study engine is kept intact under engine/.
V_OUTER <- V_INNER <- 5L
V_LASSO <- 10L
Sys.setenv(REGMODE_ENGINE="engine", REGMODE_SL_V="5",
           REGMODE_SL_LIB=paste(if (SMOKE) LIBRARY[1:3] else LIBRARY, collapse=","))
source("engine/regular_plasmode.R")
source("engine/estimators.R")
source("R/engine_ids.R")
stopifnot(identical(SL_V, V_INNER))

# Per-worker counters. A learner can fail even when the ensemble returns predictions.
audit <- new.env(parent=emptyenv())
reset_audit <- function() {
  audit$inner <- audit$penalty <- audit$errors <- audit$warnings <- 0L
  audit$rank_warnings <- audit$convergence_warnings <- audit$extreme_warnings <- 0L
  audit$bad <- FALSE
  audit$wQ <- audit$wG <- NULL
}
# Store warning counts only. Never serialize model calls or training data.
count_warning <- function(w) {
  msg <- conditionMessage(w)
  audit$warnings <- audit$warnings + 1L
  if (grepl("rank.deficien|singular",msg,ignore.case=TRUE))
    audit$rank_warnings <- audit$rank_warnings + 1L
  if (grepl("converg",msg,ignore.case=TRUE))
    audit$convergence_warnings <- audit$convergence_warnings + 1L
  if (grepl("fitted probabilities",msg,ignore.case=TRUE))
    audit$extreme_warnings <- audit$extreme_warnings + 1L
  invokeRestart("muffleWarning")
}
observe <- function(fit) {
  if(is.null(fit)) audit$errors <- audit$errors + 1L else
    audit$errors <- audit$errors + sum(fit$errorsInCVLibrary,fit$errorsInLibrary,na.rm=TRUE)
}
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
  # SuperLearner catches wrapper errors. Track every actual penalty split outside the fit.
  if (length(id) != length(Y) || length(unique(foldid)) != V_LASSO ||
      !identical(as.numeric(id), as.numeric(audit$expected_id[[audit$penalty_call + 1L]]))) {
    audit$bad <- TRUE
    stop("Unexpected patient IDs supplied to lasso")
  }
  assert_disjoint_ids(id, foldid, "lasso")
  audit$penalty_call <- audit$penalty_call + 1L
  audit$penalty <- audit$penalty + V_LASSO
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
    stopifnot(cvc$V==V_INNER)
    audit$penalty_call <- 0L
    audit$expected_id <- c(lapply(cvc$validRows, function(i) id[tr][-i]), list(id[tr]))
    fit <- tryCatch(SuperLearner::SuperLearner(Y = Y[tr], X = X[tr, , drop = FALSE], family = stats::binomial(), SL.library = lib,
                                               method = "method.NNloglik", id = id[tr], cvControl = cvc), error = function(e) NULL)
  } else {
    fit <- tryCatch(SuperLearner::SuperLearner(Y = Y[tr], X = X[tr, , drop = FALSE], family = stats::binomial(), SL.library = lib,
                                               method = "method.NNloglik", cvControl = list(V = V_INNER, stratifyCV = TRUE)),
                    error = function(e) NULL)
  }
  if (grouped) {
    if (isTRUE(audit$bad) || audit$penalty_call != V_INNER + 1L)
      stop("Could not verify all grouped penalty fits. Check the SuperLearner version.")
    if (!is.null(fit)) {
      stopifnot(identical(unname(fit$validRows), cvc$validRows))
    }
    audit$inner <- audit$inner + V_INNER
    audit$expected_id <- NULL
  }
  observe(fit)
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
  eps <- c(out$epsilon, NA_real_, NA_real_)
  c(est = out$estimates$ATE$psi, se = sqrt(out$estimates$ATE$var.psi), eps_h0 = unname(eps[1]), eps_h1 = unname(eps[2]))
}
describe <- function(d, s, fid_Q, fid_g, arm, j, gen, cell, chunk_i, seed0) {
  ok <- isTRUE(s$Q_ok) && isTRUE(s$g_ok)
  ai <- if (ok) est_aipw_cf(d, list(sl_cf = s)) else c(NA_real_, NA_real_)
  tm <- if (ok) tmle_full(d, s) else c(est = NA_real_, se = NA_real_, eps_h0 = NA_real_, eps_h1 = NA_real_)
  g <- s$g1W; qA <- ifelse(d$a == 1, s$Q1W, s$Q0W)
  wt <- function(w, nm) { v <- if (is.null(w)) NA_real_ else unname(w[grep(nm, names(w), fixed = TRUE)][1]); if (length(v)) v else NA_real_ }
  data.frame(
    design = cell$mech, chunk = chunk_i, rep = j, dataset = (chunk_i - 1L) * 32L + j,
    seed_data = seed0 + j, seed_fit = seed0 + j + c(A=5e5,B=6e5,C=7e5)[[arm]], arm = arm, smoke = SMOKE,
    inner_splits_checked = audit$inner, penalty_splits_checked = audit$penalty,
    learner_errors = audit$errors, warnings = audit$warnings,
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

# Instrument the original row-wise function without changing training or prediction.
# Intercept only the two prediction calls for each outcome fit and the one propensity call.
replay_A <- function(d) {
  fn <- fit_sl_nuis_cf
  seen <- 0L
  predict <- function(object, newdata, ...) {
    seen <<- seen + 1L
    if ("A" %in% names(newdata)) {
      if (all(newdata$A == 1)) {
        observe(object)
        audit$wQ <- rbind(audit$wQ, object$coef)
      }
    } else {
      observe(object)
      audit$wG <- rbind(audit$wG, object$coef)
    }
    stats::predict(object, newdata = newdata, ...)
  }
  environment(fn) <- environment()
  s <- fn(d)
  if (s$Q_ok && s$g_ok) stopifnot(seen == 15L, nrow(audit$wQ)==5L, nrow(audit$wG)==5L)
  s$weights_Q <- if (!is.null(audit$wQ)) colMeans(audit$wQ)
  s$weights_g <- if (!is.null(audit$wG)) colMeans(audit$wG)
  s
}

fit_one <- function(g,j,gen) {
  cell <- list(mech=g$design,delta=if(g$design=="GT") .05 else NA_real_)
  seed <- g$seed0 + j
  set.seed(seed)
  d <- draw_plasmode_with_ids(gen,cell$mech,cell$delta)
  rows <- lapply(ARMS, function(a) {
    reset_audit()
    set.seed(seed+c(A=5e5,B=6e5,C=7e5)[[a]])
    t <- proc.time()[["elapsed"]]
    r <- withCallingHandlers({
      if (a=="A") {
        # Original RNG order, including the in-sample pass.
        invisible(fit_nuis(d))
        invisible(fit_sl_nuis(d))
        st <- .Random.seed
        fq <- .strat_folds(d$y,V_OUTER)
        fg <- .strat_folds(d$a,V_OUTER)
        assign(".Random.seed",st,envir=.GlobalEnv)
        s <- replay_A(d)
      } else {
        strata <- interaction(d$a,d$y,drop=TRUE)
        if (a=="C") {
          fq <- grouped_folds(d$id,as.integer(strata),V_OUTER)
          assert_disjoint_ids(d$id,fq,"outer")
        } else fq <- rowwise_folds(strata,V_OUTER)
        fg <- fq
        s <- fit_common_folds(d, fq, grouped=a=="C")
      }
      stopifnot(length(unique(fq))==V_OUTER,length(unique(fg))==V_OUTER)
      describe(d,s,fq,fg,a,j,gen,cell,g$chunk,g$seed0)
    }, warning=count_warning)
    r$warnings <- audit$warnings
    r$warnings_rank <- audit$rank_warnings
    r$warnings_convergence <- audit$convergence_warnings
    r$warnings_extreme_glm <- audit$extreme_warnings
    r$elapsed <- proc.time()[["elapsed"]]-t
    r
  })
  do.call(rbind,rows)
}
