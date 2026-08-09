SL_V <- as.integer(Sys.getenv("REGMODE_SL_V", "5"))

.build_W <- function(d) {
  W <- as.data.frame(d$Z); colnames(W) <- paste0("V", seq_len(ncol(W))); W
}

fit_sl_nuis <- function(d, lib = SL_LIB, V = SL_V) {
  W  <- .build_W(d)
  Xq <- data.frame(A = d$a, W)
  n  <- length(d$y)
  cvc <- list(V = V, stratifyCV = TRUE)
  slQ <- tryCatch(
    SuperLearner::SuperLearner(Y = d$y, X = Xq, family = stats::binomial(),
      SL.library = lib, method = "method.NNloglik", cvControl = cvc),
    error = function(e) NULL)
  slG <- tryCatch(
    SuperLearner::SuperLearner(Y = d$a, X = W, family = stats::binomial(),
      SL.library = lib, method = "method.NNloglik", cvControl = cvc),
    error = function(e) NULL)
  Q_ok <- !is.null(slQ) && !all(slQ$coef == 0)
  g_ok <- !is.null(slG) && !all(slG$coef == 0)
  if (Q_ok) {
    Q1W <- as.vector(predict(slQ, newdata = data.frame(A = 1, W))$pred)
    Q0W <- as.vector(predict(slQ, newdata = data.frame(A = 0, W))$pred)
  } else { Q1W <- Q0W <- rep(NA_real_, n) }
  g1W <- if (g_ok) as.vector(slG$SL.predict) else rep(NA_real_, n)
  list(W = W, Q1W = Q1W, Q0W = Q0W, g1W = g1W, Q_ok = Q_ok, g_ok = g_ok,
       cvrisk_Q = if (Q_ok) slQ$cvRisk else NULL, coef_Q = if (Q_ok) slQ$coef else NULL,
       cvrisk_g = if (g_ok) slG$cvRisk else NULL, coef_g = if (g_ok) slG$coef else NULL)
}

.strat_folds <- function(strat, V) {
  fid <- integer(length(strat))
  for (lev in unique(strat)) {
    i <- which(strat == lev)

    fid[i] <- rep_len(seq_len(V), length(i))[sample.int(length(i))]
  }
  fid
}
fit_sl_nuis_cf <- function(d, lib = SL_LIB, V = SL_V) {
  W <- .build_W(d); n <- length(d$y)
  Q1W <- Q0W <- g1W <- rep(NA_real_, n)
  cvc <- list(V = V, stratifyCV = TRUE)
  fq <- .strat_folds(d$y, V); fg <- .strat_folds(d$a, V)
  Q_ok <- g_ok <- TRUE
  for (v in seq_len(V)) {

    trQ <- which(fq != v); teQ <- which(fq == v)
    slQ <- tryCatch(SuperLearner::SuperLearner(
      Y = d$y[trQ], X = data.frame(A = d$a[trQ], W[trQ, , drop = FALSE]),
      family = stats::binomial(), SL.library = lib, method = "method.NNloglik",
      cvControl = cvc), error = function(e) NULL)
    if (is.null(slQ) || all(slQ$coef == 0)) Q_ok <- FALSE
    else {
      Q1W[teQ] <- as.vector(predict(slQ, newdata = data.frame(A = 1, W[teQ, , drop = FALSE]))$pred)
      Q0W[teQ] <- as.vector(predict(slQ, newdata = data.frame(A = 0, W[teQ, , drop = FALSE]))$pred)
    }

    trG <- which(fg != v); teG <- which(fg == v)
    slG <- tryCatch(SuperLearner::SuperLearner(
      Y = d$a[trG], X = W[trG, , drop = FALSE],
      family = stats::binomial(), SL.library = lib, method = "method.NNloglik",
      cvControl = cvc), error = function(e) NULL)
    if (is.null(slG) || all(slG$coef == 0)) g_ok <- FALSE
    else g1W[teG] <- as.vector(predict(slG, newdata = W[teG, , drop = FALSE])$pred)
  }
  if (anyNA(c(Q1W, Q0W))) Q_ok <- FALSE
  if (anyNA(g1W))         g_ok <- FALSE
  list(W = W, Q1W = Q1W, Q0W = Q0W, g1W = g1W, Q_ok = Q_ok, g_ok = g_ok, cf = TRUE, V = V)
}
