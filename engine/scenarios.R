build_scenarios <- function() {
  st  <- expand.grid(mech = "ST", delta = NA,
                     outcome = c("correct", "wrong"), eta = 1,
                     stringsAsFactors = FALSE)
  gt  <- expand.grid(mech = "GT", delta = c(0.01, 0.02, 0.05, 0.10, 0.20),
                     outcome = c("correct", "wrong"), eta = 1,
                     stringsAsFactors = FALSE)
  gtc <- expand.grid(mech = "GT", delta = 0.05,
                     outcome = c("correct", "wrong"), eta = c(0.5, 1.5),
                     stringsAsFactors = FALSE)
  cells <- rbind(st, gt, gtc)
  cells$cell_id <- sprintf("c%02d", seq_len(nrow(cells)))
  cells$coarsen_K <- Inf
  cells
}

build_coarse_scenarios <- function(Ks = c(6, 11, 23, 45)) {
  g <- expand.grid(coarsen_K = Ks, mech = c("ST", "GT"), stringsAsFactors = FALSE)
  g$delta   <- ifelse(g$mech == "ST", NA, 0.05)
  g$outcome <- "correct"; g$eta <- 1
  g$cell_id <- sprintf("k%03d_%s", g$coarsen_K, g$mech)
  g[, c("cell_id", "mech", "delta", "outcome", "eta", "coarsen_K")]
}

build_cf_scenarios <- function() {
  data.frame(
    cell_id   = c("cf_ST_fine", "cf_GT05_fine", "cf_ST_k006"),
    mech      = c("ST",         "GT",           "ST"),
    delta     = c(NA,            0.05,          NA),
    outcome   = "correct",
    eta       = 1,
    coarsen_K = c(Inf,           Inf,           6),
    stringsAsFactors = FALSE
  )
}

run_cell <- function(cell, n_reps, rhc, vars, treat, outcome, estimators, seed0 = 1L,
                     coarsen_K = Inf, cores = 1L, do_cf = FALSE) {
  bstar <- log(2)
  gen <- if (identical(cell$outcome, "correct"))
    build_generator(rhc, vars, treat, outcome, beta_star = bstar,
                    gamma_mult = cell$eta, event_rate = 0.5, coarsen_K = coarsen_K)
  else
    build_generator(rhc, vars, treat, outcome, beta_star = bstar,
                    gamma_mult = cell$eta, event_rate = 0.5,
                    em_covariate = "meanbp1", em_coef = 1.4,
                    curv_covariate = "crea1", curv_coef = 0.9, coarsen_K = coarsen_K)
  Knt <- length(estimators)

  one <- function(j) tryCatch({
    set.seed(seed0 + j)
    d <- if (identical(cell$mech, "ST")) sample_treatment_plasmode(gen)
         else regular_plasmode(gen, delta = cell$delta)
    set.seed(seed0 + 500000L + j)
    f <- fit_nuis(d); f$sl <- fit_sl_nuis(d)
    if (do_cf) f$sl_cf <- fit_sl_nuis_cf(d)
    est <- se <- rep(NA_real_, Knt)
    for (k in seq_len(Knt)) { r <- estimators[[k]](d, f); est[k] <- r[1]; se[k] <- r[2] }
    list(est = est, se = se, ess = d$ess, Q_ok = f$sl$Q_ok, g_ok = f$sl$g_ok)
  }, error = function(e) NULL)
  reps <- if (cores > 1L)
    parallel::mclapply(seq_len(n_reps), one, mc.cores = cores, mc.preschedule = FALSE)
  else lapply(seq_len(n_reps), one)
  ok  <- !vapply(reps, is.null, logical(1))
  est <- se <- matrix(NA_real_, n_reps, Knt); ess <- rep(NA_real_, n_reps)
  for (j in which(ok)) { est[j, ] <- reps[[j]]$est; se[j, ] <- reps[[j]]$se; ess[j] <- reps[[j]]$ess }
  slQ_fail <- sum(vapply(reps[ok], function(r) !isTRUE(r$Q_ok), logical(1)))
  slG_fail <- sum(vapply(reps[ok], function(r) !isTRUE(r$g_ok), logical(1)))
  list(cell = cell, truth = gen$truth_RD, est = est, se = se, ess = ess,
       estimators = names(estimators), n_attempt = n_reps, coarsen_K = coarsen_K,
       worker_fail = sum(!ok), slQ_fail = slQ_fail, slG_fail = slG_fail)
}
