#!/usr/bin/env Rscript
# OPTIONAL cohort path. Two numerical checks of the calculated large-sample limit of the normalized
# IPW estimator under a generated-treatment design with a propensity floor (Proposition 2(d)).
# Both use the unmodified study generator (engine/regular_plasmode.R) and the estimator code of
# engine/estimators.R. Only aggregates are written.
#
#   A. Very large datasets. One dataset of `big_m` rows is represented by per-patient counts
#      (rows drawn, treated rows, events by arm), which carry the same likelihood and the same
#      weighted sums as the rows themselves. The estimate should agree with the calculated limit
#      up to Monte Carlo error of order sqrt(V / big_m).
#   B. Study-size datasets (m = n), IPW only, `J` datasets per cell in a follow-up run. This gives the
#      finite-sample bias with a smaller Monte Carlo error than the 1,000 archived datasets.
#
# The design without a floor is not simulated (its row in the paper is a calculation).
#
#   Rscript revision/R/05b_ipw_limit_check.R --cohort <path/to/rhc.rds> [--engine engine] \
#       [--out revision/inputs/design] [--J 4000] [--big-m 1e9] [--big-reps 5] [--workers 4]
#
# Needs design_clipping.csv in --out (script 05). Output: design_ipw_check.csv; every row records the
# number of datasets attempted and the R version of the run.
# The run is resumable: each finished cell is appended to design_ipw_check.partial.csv, and a
# restart with the same settings skips the cells already there. Seeds depend on the cell and the
# dataset index only, so an interrupted and resumed run gives the same numbers as an uninterrupted one
# (the shipped file comes from a resumed run; whole numbers re-read from the partial file are written
# without quotation marks).

source(file.path(Sys.getenv("REVISION_DIR", "revision"), "R", "00_common.R"))
opt <- parse_args(list(cohort = NA, engine = file.path(dirname(revision_dir()), "engine"),
                       out = file.path(revision_dir(), "inputs", "design"),
                       J = "4000", big_m = "1e9", big_reps = "5", workers = "4"))
if (is.na(opt$cohort)) stop("give --cohort <path to rhc.rds> (see data-raw/prepare_rhc.R)", call. = FALSE)
J <- as.integer(opt$J); BIG_M <- as.numeric(opt$big_m); BIG_REPS <- as.integer(opt$big_reps)
WORKERS <- as.integer(opt$workers)
stopifnot(BIG_M < .Machine$integer.max)
Sys.setenv(REGMODE_ENGINE = opt$engine)
source(file.path(opt$engine, "regular_plasmode.R"))
source(file.path(opt$engine, "estimators.R"))
source(file.path(revision_dir(), "R", "engine_ids.R"))
obj <- readRDS(opt$cohort); rhc <- obj$data; vars <- obj$vars; n <- nrow(rhc)
clipd <- read.csv(file.path(opt$out, "design_clipping.csv"), stringsAsFactors = FALSE)
limit_of <- function(oc, d) clipd$limit_bias_ipw[clipd$outcome == oc & abs(clipd$floor - d) < 1e-9]

FLOORS <- c(0.01, 0.02, 0.05, 0.10, 0.20)
cells <- expand.grid(floor = FLOORS, outcome = c("correct", "wrong"), stringsAsFactors = FALSE)
cells$index <- seq_len(nrow(cells))
SEED_BIG <- 610000000L; SEED_FIN <- 620000000L       # historical schedule, including 20 c06 seeds also used in the main grid (see 08)
partial <- file.path(opt$out, "design_ipw_check.partial.csv")
done <- if (file.exists(partial)) read.csv(partial, stringsAsFactors = FALSE) else NULL
if (!is.null(done) && !all(done$n_datasets[done$check == "large_m"] == BIG_REPS & done$rows_per_dataset[done$check == "large_m"] == BIG_M))
  stop("partial file was made with other settings; delete ", partial, call. = FALSE)
R_VERSION <- as.character(getRversion())
if (!is.null(done)) {
  if (!all(c("n_attempted", "r_version") %in% names(done)))
    stop("partial file lacks the columns n_attempted and r_version; delete ", partial, call. = FALSE)
  if (!all(done$n_attempted[done$check == "study_size"] == J))
    stop("partial file was made with another --J; delete ", partial, call. = FALSE)
  if (!all(done$r_version == R_VERSION))
    stop("partial file was made with R ", done$r_version[1], "; delete ", partial, call. = FALSE)
}

# propensity fit and estimator exactly as engine/estimators.R::fit_nuis (g component) and est_ipw
ipw_only <- function(d) {
  Xg <- cbind(1, d$Z)
  gc <- suppressWarnings(glm.fit(Xg, d$a, family = binomial()))$coefficients
  est_ipw(d, list(g = clip(as.vector(plogis(Xg %*% gc)))))
}

rows <- if (is.null(done)) list() else list(done[setdiff(names(done), "z")])
for (ci in seq_len(nrow(cells))) {
  oc <- cells$outcome[ci]; d <- cells$floor[ci]
  if (!is.null(done) && sum(done$outcome == oc & abs(done$floor - d) < 1e-9) == 2L) { message("skip (done): ", oc, " floor ", d); next }
  gen <- build_cell_generator(list(outcome = oc, eta = 1, coarsen_K = Inf), rhc, vars)
  ix <- seq_len(n); q1 <- plogis(gen$lp(1, ix)); q0 <- plogis(gen$lp(0, ix)); psi <- mean(q1 - q0)
  stopifnot(abs(psi - gen$truth_RD) < 1e-15)
  g <- pmin(pmax(gen$ps, d), 1 - d); Xg <- cbind(1, gen$Z)

  # the shortcut estimator equals the engine's fit_nuis + est_ipw on engine-generated datasets
  for (j in 1:3) {
    set.seed(SEED_FIN + 1000000L * ci + j); dd <- regular_plasmode(gen, delta = d)
    stopifnot(identical(ipw_only(dd), est_ipw(dd, fit_nuis(dd))))
  }

  # ---- A. very large datasets through per-patient counts -----------------------------------
  big <- vapply(seq_len(BIG_REPS), function(r) {
    set.seed(SEED_BIG + 1000L * ci + r)
    N  <- as.vector(rmultinom(1, BIG_M, rep(1 / n, n)))
    T1 <- rbinom(n, N, g); E1 <- rbinom(n, T1, q1); E0 <- rbinom(n, N - T1, q0)
    stopifnot(all(N > 0))
    bh <- suppressWarnings(glm.fit(Xg, T1 / N, weights = N, family = binomial(),
                                   control = glm.control(epsilon = 1e-12, maxit = 100)))$coefficients
    gh <- clip(as.vector(plogis(Xg %*% bh)))
    sum(E1 / gh) / sum(T1 / gh) - sum(E0 / (1 - gh)) / sum((N - T1) / (1 - gh)) - psi
  }, 0)
  rows[[length(rows) + 1L]] <- data.frame(
    check = "large_m", outcome = oc, floor = d, rows_per_dataset = BIG_M, n_datasets = BIG_REPS,
    limit_bias = limit_of(oc, d), mean_bias = mean(big), mcse = sd(big) / sqrt(BIG_REPS),
    emp_sd = sd(big), coverage = NA_real_, seed_first = SEED_BIG + 1000L * ci + 1L,
    n_attempted = BIG_REPS, r_version = R_VERSION, stringsAsFactors = FALSE)

  # ---- B. study-size datasets, IPW only --------------------------------------------------------
  cl <- parallel::makeCluster(WORKERS)
  parallel::clusterExport(cl, c("gen", "d", "ci", "SEED_FIN", "ipw_only", "regular_plasmode", "est_ipw", "clip"),
                          envir = environment())
  res <- parallel::parLapply(cl, seq_len(J), function(j) {
    set.seed(SEED_FIN + 1000000L * ci + j)
    tryCatch(ipw_only(regular_plasmode(gen, delta = d)), error = function(e) c(NA_real_, NA_real_))
  })
  parallel::stopCluster(cl)
  est <- vapply(res, `[`, 0, 1); se <- vapply(res, `[`, 0, 2)
  p <- perf(est, se, psi)
  rows[[length(rows) + 1L]] <- data.frame(
    check = "study_size", outcome = oc, floor = d, rows_per_dataset = n, n_datasets = p$n_est,
    limit_bias = limit_of(oc, d), mean_bias = p$bias, mcse = p$mcse_bias, emp_sd = p$emp_sd,
    coverage = p$coverage, seed_first = SEED_FIN + 1000000L * ci + 1L,
    n_attempted = p$n_attempt, r_version = R_VERSION, stringsAsFactors = FALSE)
  message(sprintf("%s floor %.2f: limit %+.4f pp | large m %+.4f (%.4f) | m = n %+.4f (%.4f), J = %d",
                  oc, d, 100 * limit_of(oc, d), 100 * mean(big), 100 * sd(big) / sqrt(BIG_REPS),
                  100 * p$bias, 100 * p$mcse_bias, p$n_est))
  write_csv_plain(do.call(rbind, rows), partial)
}
out <- do.call(rbind, rows)
stopifnot(nrow(out) == 2L * nrow(cells), all(out$n_attempted[out$check == "study_size"] == J),
          all(out$n_attempted[out$check == "large_m"] == BIG_REPS), all(out$n_datasets <= out$n_attempted),
          all(out$n_datasets[out$check == "study_size"] >= J - 50L))
out <- out[order(match(out$outcome, c("correct", "wrong")), out$floor, match(out$check, c("large_m", "study_size"))), ]
out$z <- (out$mean_bias - out$limit_bias) / out$mcse
write_csv_plain(out, file.path(opt$out, "design_ipw_check.csv"))
unlink(partial)
message("wrote ", file.path(opt$out, "design_ipw_check.csv"))
