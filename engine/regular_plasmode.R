build_generator <- function(data, covariates, treat, outcome, beta_star,
                            gamma_mult = 1, em_covariate = NULL, em_coef = 0,
                            curv_covariate = NULL, curv_coef = 0, event_rate = NULL,
                            coarsen_K = Inf) {
  Zfull <- scale(model.matrix(reformulate(covariates), data = data)[, -1, drop = FALSE])
  A <- as.numeric(data[[treat]]); Y <- as.numeric(data[[outcome]]); n <- nrow(data)

  if (is.finite(coarsen_K)) {
    psf <- as.vector(plogis(cbind(1, Zfull) %*%
             glm.fit(cbind(1, Zfull), A, family = binomial())$coefficients))
    br <- quantile(psf, seq(0, 1, length.out = coarsen_K + 1)); br[1] <- -Inf; br[length(br)] <- Inf
    strat <- cut(psf, br, labels = FALSE)
    Z <- model.matrix(~ factor(strat))[, -1, drop = FALSE]
  } else Z <- Zfull
  ofit  <- glm.fit(cbind(1, A, Z), Y, family = binomial())$coefficients
  a0    <- ofit[1]; gcoef <- gamma_mult * ofit[-(1:2)]
  zem   <- if (!is.null(em_covariate))   Z[, em_covariate]   else rep(0, n)
  zcv   <- if (!is.null(curv_covariate)) Z[, curv_covariate] else rep(0, n)

  if (!is.null(event_rate)) {
    base <- function(d) mean(plogis(d + beta_star * A + as.vector(Z %*% gcoef) +
                                     A * em_coef * zem + curv_coef * (zcv^2 - 1)))
    a0 <- uniroot(function(d) base(d) - event_rate, c(-10, 10))$root
  }
  lp <- function(a, idx) {
    a0 + beta_star * a + as.vector(Z[idx, , drop = FALSE] %*% gcoef) +
      a * em_coef * zem[idx] + curv_coef * (zcv[idx]^2 - 1)
  }
  ps <- as.vector(plogis(cbind(1, Z) %*% glm.fit(cbind(1, Z), A, family = binomial())$coefficients))
  truth_RD <- mean(plogis(lp(1, seq_len(n))) - plogis(lp(0, seq_len(n))))
  list(Z = Z, A = A, ps = ps, n = n, lp = lp, truth_RD = truth_RD, truth_condOR = beta_star)
}

regular_plasmode <- function(gen, delta = 0.05, size = gen$n) {
  g   <- pmin(pmax(gen$ps, delta), 1 - delta)
  idx <- sample.int(gen$n, size, replace = TRUE)
  a   <- rbinom(size, 1, g[idx])
  y   <- rbinom(size, 1, plogis(gen$lp(a, idx)))
  w   <- a / g[idx] + (1 - a) / (1 - g[idx])
  list(y = y, a = a, Z = gen$Z[idx, , drop = FALSE], truth_RD = gen$truth_RD,
       delta = delta, ess = sum(w)^2 / sum(w^2))
}

sample_treatment_plasmode <- function(gen, size = gen$n) {
  idx <- sample.int(gen$n, size, replace = TRUE)
  a   <- gen$A[idx]
  y   <- rbinom(size, 1, plogis(gen$lp(a, idx)))
  list(y = y, a = a, Z = gen$Z[idx, , drop = FALSE], truth_RD = gen$truth_RD,
       delta = NA, ess = NA)
}
