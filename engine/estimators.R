suppressMessages({library(tmle); library(SuperLearner); library(MatchIt)})
plogis <- stats::plogis; qlogis <- stats::qlogis
clip <- function(x, lo = 0.01, hi = 0.99) pmin(pmax(x, lo), hi)
SL_LIB <- trimws(strsplit(Sys.getenv("REGMODE_SL_LIB",
  "SL.mean,SL.glm,SL.glmnet,SL.earth,SL.ranger,tmle.SL.dbarts2"), ",")[[1]])

fit_nuis <- function(d) {
  X  <- cbind(1, d$a, d$Z)
  qb <- suppressWarnings(glm.fit(X, d$y, family = binomial()))$coefficients
  Xg <- cbind(1, d$Z)
  gc <- suppressWarnings(glm.fit(Xg, d$a, family = binomial()))$coefficients
  list(X = X, qb = qb,
       qA = as.vector(plogis(X %*% qb)),
       q1 = as.vector(plogis(cbind(1, 1, d$Z) %*% qb)),
       q0 = as.vector(plogis(cbind(1, 0, d$Z) %*% qb)),
       g  = clip(as.vector(plogis(Xg %*% gc))))
}

est_unadj <- function(d, f) {
  m1 <- mean(d$y[d$a == 1]); m0 <- mean(d$y[d$a == 0])
  n1 <- sum(d$a == 1); n0 <- sum(d$a == 0)
  c(m1 - m0, sqrt(m1*(1-m1)/n1 + m0*(1-m0)/n0))
}
est_gcomp <- function(d, f) {
  q1 <- f$q1; q0 <- f$q0; psi <- mean(q1 - q0)
  se <- tryCatch({
    w <- f$qA * (1 - f$qA); V <- chol2inv(chol(crossprod(f$X * sqrt(w))))
    X1 <- cbind(1, 1, d$Z); X0 <- cbind(1, 0, d$Z)
    grad <- colMeans(as.vector(q1*(1-q1))*X1 - as.vector(q0*(1-q0))*X0)
    sqrt(as.numeric(t(grad) %*% V %*% grad))
  }, error = function(e) NA_real_)
  c(psi, se)
}
est_ipw <- function(d, f) {
  a <- d$a; y <- d$y; g <- f$g; n <- length(y)
  w1 <- a/g; w0 <- (1-a)/(1-g)
  mu1 <- sum(w1*y)/sum(w1); mu0 <- sum(w0*y)/sum(w0)
  if1 <- w1*(y-mu1)/mean(w1); if0 <- w0*(y-mu0)/mean(w0)
  c(mu1 - mu0, sd(if1 - if0)/sqrt(n))
}
est_aipw <- function(d, f) {
  a <- d$a; y <- d$y; n <- length(y)
  IF <- a*(y-f$q1)/f$g + f$q1 - ((1-a)*(y-f$q0)/(1-f$g) + f$q0)
  c(mean(IF), sd(IF)/sqrt(n))
}

est_aipw_sl <- function(d, f) {
  s <- f$sl; if (is.null(s) || !s$Q_ok || !s$g_ok) return(c(NA_real_, NA_real_))
  a <- d$a; y <- d$y; n <- length(y); g <- clip(s$g1W, 0.025, 0.975)
  IF <- a*(y-s$Q1W)/g + s$Q1W - ((1-a)*(y-s$Q0W)/(1-g) + s$Q0W)
  c(mean(IF), sd(IF)/sqrt(n))
}

.tmle_provided <- function(d, Q0, Q1, g1, gbound) {
  W <- as.data.frame(d$Z); colnames(W) <- paste0("V", seq_len(ncol(W)))
  out <- tryCatch(
    tmle::tmle(Y = d$y, A = d$a, W = W, Q = cbind(Q0, Q1), g1W = g1,
               family = "binomial", gbound = gbound),
    error = function(e) NULL)
  if (is.null(out)) return(c(NA_real_, NA_real_))
  c(out$estimates$ATE$psi, sqrt(out$estimates$ATE$var.psi))
}
est_tmle     <- function(d, f) { s <- f$sl; if (is.null(s)||!s$Q_ok||!s$g_ok) return(c(NA_real_,NA_real_))
                                 .tmle_provided(d, s$Q0W, s$Q1W, s$g1W, 0.025) }
est_tmle_gb01<- function(d, f) { s <- f$sl; if (is.null(s)||!s$Q_ok||!s$g_ok) return(c(NA_real_,NA_real_))
                                 .tmle_provided(d, s$Q0W, s$Q1W, s$g1W, 0.01)  }
est_tmle_gb10<- function(d, f) { s <- f$sl; if (is.null(s)||!s$Q_ok||!s$g_ok) return(c(NA_real_,NA_real_))
                                 .tmle_provided(d, s$Q0W, s$Q1W, s$g1W, 0.10)  }
est_tmle_glm <- function(d, f) { .tmle_provided(d, f$q0, f$q1, f$g, 0.025) }

est_aipw_cf <- function(d, f) {
  s <- f$sl_cf; if (is.null(s) || !s$Q_ok || !s$g_ok) return(c(NA_real_, NA_real_))
  a <- d$a; y <- d$y; n <- length(y); g <- clip(s$g1W, 0.025, 0.975)
  IF <- a*(y-s$Q1W)/g + s$Q1W - ((1-a)*(y-s$Q0W)/(1-g) + s$Q0W)
  c(mean(IF), sd(IF)/sqrt(n))
}
est_tmle_cf <- function(d, f) {
  s <- f$sl_cf; if (is.null(s) || !s$Q_ok || !s$g_ok) return(c(NA_real_, NA_real_))
  .tmle_provided(d, s$Q0W, s$Q1W, s$g1W, 0.025)
}

est_match <- function(d, f) {
  W <- as.data.frame(d$Z); colnames(W) <- paste0("V", seq_len(ncol(W)))
  df <- data.frame(y = d$y, a = d$a, W)
  out <- tryCatch({
    m  <- MatchIt::matchit(reformulate(colnames(W), "a"), data = df,
                           method = "subclass", subclass = 10, estimand = "ATE")
    md <- MatchIt::match.data(m)
    p1 <- weighted.mean(md$y[md$a == 1], md$weights[md$a == 1])
    p0 <- weighted.mean(md$y[md$a == 0], md$weights[md$a == 0])
    p1 - p0
  }, error = function(e) NA_real_)
  c(out, NA_real_)
}

ESTIMATORS <- list(
  Unadjusted      = est_unadj,
  `g-computation` = est_gcomp,
  Matching        = est_match,
  IPW             = est_ipw,
  AIPW            = est_aipw,
  `AIPW-SL`       = est_aipw_sl,
  `TMLE-glm`      = est_tmle_glm,
  TMLE            = est_tmle,
  `TMLE-gb.01`    = est_tmle_gb01,
  `TMLE-gb.10`    = est_tmle_gb10
)

ESTIMATORS_CF <- list(
  `AIPW-SL`  = est_aipw_sl,
  TMLE       = est_tmle,
  `TMLE-glm` = est_tmle_glm,
  `AIPW-cf`  = est_aipw_cf,
  `TMLE-cf`  = est_tmle_cf
)

source(file.path(Sys.getenv("REGMODE_ENGINE", "engine"), "sl_nuisance.R"))
