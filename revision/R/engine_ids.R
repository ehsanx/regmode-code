# Source-ID-returning twins of the study generator's two sampling functions.
#
# engine/regular_plasmode.R draws a replicate but does not return which source patient each
# simulated row came from. The functions below repeat the engine's random-number calls in the
# same order and additionally return the source row index (`id`). `check_engine_ids()` asserts
# that, under the same seed, they reproduce the engine's (y, a, Z) exactly.
#
# The index is used only for diagnostics and fold assignment; it is never written to disk
# together with covariates.

draw_plasmode_with_ids <- function(gen, mech, delta = NA_real_, size = gen$n) {
  idx <- sample.int(gen$n, size, replace = TRUE)
  if (identical(mech, "ST")) {
    a <- gen$A[idx]; ess <- NA_real_; g <- NULL
  } else {
    g <- pmin(pmax(gen$ps, delta), 1 - delta)
    a <- stats::rbinom(size, 1, g[idx])
  }
  y <- stats::rbinom(size, 1, stats::plogis(gen$lp(a, idx)))
  if (!is.null(g)) {
    w <- a / g[idx] + (1 - a) / (1 - g[idx]); ess <- sum(w)^2 / sum(w^2)
  }
  list(y = y, a = a, Z = gen$Z[idx, , drop = FALSE], truth_RD = gen$truth_RD,
       delta = if (identical(mech, "ST")) NA else delta, ess = ess, id = idx)
}

# Build the generator of one scenario row exactly as engine/scenarios.R::run_cell does.
build_cell_generator <- function(cell, rhc, vars, treat = "swang1", outcome = "death") {
  ck <- if (is.null(cell$coarsen_K) || is.na(cell$coarsen_K)) Inf else cell$coarsen_K
  if (identical(cell$outcome, "correct"))
    build_generator(rhc, vars, treat, outcome, beta_star = log(2), gamma_mult = cell$eta,
                    event_rate = 0.5, coarsen_K = ck)
  else
    build_generator(rhc, vars, treat, outcome, beta_star = log(2), gamma_mult = cell$eta,
                    event_rate = 0.5, em_covariate = "meanbp1", em_coef = 1.4,
                    curv_covariate = "crea1", curv_coef = 0.9, coarsen_K = ck)
}

check_engine_ids <- function(gen, seed = 20261209L) {
  set.seed(seed); e1 <- sample_treatment_plasmode(gen)
  set.seed(seed); m1 <- draw_plasmode_with_ids(gen, "ST")
  set.seed(seed); e2 <- regular_plasmode(gen, delta = 0.05)
  set.seed(seed); m2 <- draw_plasmode_with_ids(gen, "GT", 0.05)
  ok <- identical(e1$y, m1$y) && identical(e1$a, m1$a) && identical(e1$Z, m1$Z) &&
        identical(e2$y, m2$y) && identical(e2$a, m2$a) && identical(e2$Z, m2$Z) &&
        isTRUE(all.equal(e2$ess, m2$ess)) &&
        identical(unname(m1$Z), unname(gen$Z[m1$id, , drop = FALSE])) && identical(m1$a, gen$A[m1$id])
  if (!ok) stop("ID-returning generator does not reproduce the study engine", call. = FALSE)
  invisible(TRUE)
}
