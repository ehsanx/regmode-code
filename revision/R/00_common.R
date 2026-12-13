# Shared helpers for the coverage-revision analyses.
# Sourced by every script in revision/R/. No side effects beyond defining objects.

# ---- command-line options: --key value pairs; flags without a value become TRUE ----------
parse_args <- function(defaults = list(), args = commandArgs(trailingOnly = TRUE)) {
  out <- defaults
  i <- 1L
  while (i <= length(args)) {
    a <- args[i]
    if (!startsWith(a, "--")) stop("unexpected argument: ", a, call. = FALSE)
    key <- gsub("-", "_", substring(a, 3L), fixed = TRUE)
    if (i < length(args) && !startsWith(args[i + 1L], "--")) {
      out[[key]] <- args[i + 1L]; i <- i + 2L
    } else {
      out[[key]] <- TRUE; i <- i + 1L
    }
  }
  out
}

# Directory holding this revision tree (…/revision). Works for `Rscript path/to/script.R`
# and for scripts sourced by build_all.R (which sets REVISION_DIR).
revision_dir <- function() {
  env <- Sys.getenv("REVISION_DIR", "")
  if (nzchar(env)) return(normalizePath(env, winslash = "/", mustWork = TRUE))
  fa <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(fa)) {
    p <- normalizePath(sub("^--file=", "", fa[1L]), winslash = "/", mustWork = TRUE)
    d <- dirname(p)
    if (basename(d) %in% c("R", "experiment")) d <- dirname(d)
    return(d)
  }
  normalizePath("revision", winslash = "/", mustWork = TRUE)
}

ensure_dir <- function(d) { dir.create(d, showWarnings = FALSE, recursive = TRUE); invisible(d) }

# ---- estimator labels --------------------------------------------------------------------
# archive label (as stored in the chunk files) -> column key used in the shipped records
EST_KEYS <- c(
  "Unadjusted"    = "unadj",
  "g-computation" = "gcomp",
  "Matching"      = "subclass",      # propensity-score subclassification (point estimate only)
  "IPW"           = "ipw",
  "AIPW"          = "aipw",
  "AIPW-SL"       = "aipw_sl",
  "TMLE-glm"      = "tmle_glm",
  "TMLE"          = "tmle_sl",
  "TMLE-gb.01"    = "tmle_sl_gb01",
  "TMLE-gb.10"    = "tmle_sl_gb10",
  "AIPW-cf"       = "aipw_cf",
  "TMLE-cf"       = "tmle_cf"
)
# reader-facing names used in tables and figures
EST_PAPER <- c(
  unadj        = "Unadjusted",
  gcomp        = "g-computation",
  subclass     = "PS subclassification",
  ipw          = "IPW, logistic",
  aipw         = "AIPW, logistic",
  tmle_glm     = "TMLE, logistic",
  aipw_sl      = "AIPW, super learner",
  tmle_sl      = "TMLE, super learner",
  tmle_sl_gb01 = "TMLE, super learner, bound 0.01",
  tmle_sl_gb10 = "TMLE, super learner, bound 0.10",
  aipw_cf      = "AIPW, super learner, out-of-fold",
  tmle_cf      = "TMLE, super learner, out-of-fold"
)

Z975 <- 1.96   # the multiplier used by the archived aggregation scripts (not qnorm(0.975))

# ---- exact text round trip for doubles ---------------------------------------------------
fmt17 <- function(x) { s <- sprintf("%.17g", x); s[is.na(x)] <- "NA"; s }

write_csv_gz <- function(df, path) {
  con <- gzfile(path, open = "wb", compression = 9)
  on.exit(close(con))
  num <- vapply(df, is.double, logical(1))
  df[num] <- lapply(df[num], fmt17)
  write.table(df, con, sep = ",", quote = FALSE, row.names = FALSE, na = "NA", eol = "\n")
  invisible(path)
}
read_csv_gz <- function(path) {
  con <- gzfile(path, open = "rt"); on.exit(close(con))
  read.csv(con, stringsAsFactors = FALSE, check.names = FALSE, na.strings = "NA")
}
write_csv_plain <- function(df, path) {
  num <- vapply(df, is.double, logical(1))
  df[num] <- lapply(df[num], fmt17)
  con <- file(path, open = "wb"); on.exit(close(con))
  write.table(df, con, sep = ",", quote = TRUE, row.names = FALSE, na = "NA", eol = "\n",
              qmethod = "double")
  invisible(path)
}

sha256_file <- function(path) {
  if (exists("sha256sum", envir = asNamespace("tools"), inherits = FALSE)) {
    hash <- unname(get("sha256sum", envir = asNamespace("tools"))(path))
  } else if (requireNamespace("digest", quietly = TRUE)) {
    hash <- digest::digest(path, algo = "sha256", file = TRUE)
  } else {
    out <- system2("sha256sum", shQuote(path), stdout = TRUE)
    hash <- sub(" .*$", "", out[1L])
  }
  if (length(hash) != 1L || is.na(hash) || !grepl("^[a-fA-F0-9]{64}$", hash))
    stop("Cannot compute SHA-256 for ", path)
  hash
}

# Hash text with LF line endings, independent of git's checkout convention.
content_hash <- function(p) {                       # c(bytes, sha256, content) of one file
  size <- file.size(p); raw <- readBin(p, "raw", n = size)
  if (any(raw[seq_len(min(size, 8000))] == as.raw(0L)))
    return(c(bytes = format(size, scientific = FALSE), sha256 = sha256_file(p), content = "binary"))
  cr <- which(raw == as.raw(13L)); cr <- cr[cr < length(raw)]
  cr <- cr[raw[cr + 1L] == as.raw(10L)]              # CR that is followed by LF
  if (!length(cr)) return(c(bytes = format(size, scientific = FALSE), sha256 = sha256_file(p), content = "text"))
  tmp <- tempfile("lf"); on.exit(unlink(tmp)); writeBin(raw[-cr], tmp)
  c(bytes = format(length(raw) - length(cr), scientific = FALSE), sha256 = sha256_file(tmp), content = "text")
}

# ---- Monte Carlo summaries: one simulated dataset is the unit -----------------------------
# est, se: vectors over datasets (NA = not available). truth: scalar.
# Denominator rules (identical to the archived aggregation):
#   point summaries  -> datasets with a finite point estimate
#   coverage, misses -> datasets with a finite point estimate AND a finite standard error
perf <- function(est, se, truth) {
  ok  <- is.finite(est)
  e   <- est[ok]; s <- se[ok]
  n   <- length(e)
  okc <- is.finite(s)
  err <- e - truth
  cover <- abs(err[okc]) <= Z975 * s[okc]
  below <- (e[okc] + Z975 * s[okc]) < truth     # whole interval below the truth
  above <- (e[okc] - Z975 * s[okc]) > truth     # whole interval above the truth
  nc  <- sum(okc)
  sdv <- if (n > 1) stats::sd(e) else NA_real_
  mse <- mean(err^2)
  cov <- if (nc) mean(cover) else NA_real_
  rms_se <- if (nc) sqrt(mean(s[okc]^2)) else NA_real_
  # Dataset-level delta method. Use the same cases in the two components
  # of the ratio and retain the covariance of their influence values.
  mcse_sd <- mcse_ratio <- NA_real_
  if (n > 1L && sdv > 0) {
    squared <- (e - mean(e))^2
    sd_change <- sdv * (squared / mean(squared) - 1) / 2
    mcse_sd <- stats::sd(sd_change) / sqrt(n)
    if (nc > 1L && rms_se > 0) {
      rms_change <- numeric(n)
      rms_change[okc] <- (n / nc) * (s[okc]^2 / rms_se^2 - 1) / 2
      ratio_change <- (rms_se / sdv) * (rms_change - sd_change / sdv)
      mcse_ratio <- stats::sd(ratio_change) / sqrt(n)
    }
  }
  list(
    n_attempt = length(est), n_est = n, n_cov = nc,
    bias = mean(err), mcse_bias = sdv / sqrt(n),
    emp_sd = sdv, mcse_emp_sd = mcse_sd,
    rmse = sqrt(mse), mcse_rmse = stats::sd(err^2) / (2 * sqrt(mse) * sqrt(n)),
    coverage = cov, mcse_cov = if (nc) sqrt(cov * (1 - cov) / nc) else NA_real_,
    miss_below = if (nc) sum(below) else NA_integer_,
    miss_above = if (nc) sum(above) else NA_integer_,
    mean_se = if (nc) mean(s[okc]) else NA_real_,
    rms_se = rms_se,
    se_ratio = rms_se / sdv,
    mcse_se_ratio = mcse_ratio
  )
}

# Paired difference of two coverage indicators on datasets where both intervals exist.
paired_cov_diff <- function(est_a, se_a, est_b, se_b, truth) {
  ok <- is.finite(est_a) & is.finite(se_a) & is.finite(est_b) & is.finite(se_b)
  ca <- abs(est_a[ok] - truth) <= Z975 * se_a[ok]
  cb <- abs(est_b[ok] - truth) <= Z975 * se_b[ok]
  d  <- as.numeric(cb) - as.numeric(ca)
  list(n = sum(ok), cov_a = mean(ca), cov_b = mean(cb), diff = mean(d),
       mcse = stats::sd(d) / sqrt(sum(ok)),
       both = sum(ca & cb), only_a = sum(ca & !cb), only_b = sum(!ca & cb), neither = sum(!ca & !cb))
}

# TMLE minus AIPW, within the same saved datasets. Estimates and reported
# intervals use the same finite pairs. No joining across treatment designs.
compare_estimators <- function(rows, truth, fit) {
  stopifnot(nrow(rows) > 1L, length(unique(rows$cell_id)) == 1L, length(truth) == 1L,
            is.finite(truth), !anyDuplicated(rows$dataset), !anyDuplicated(rows$seed_data))
  a <- rows[[paste0("est_aipw_", fit)]]; sa <- rows[[paste0("se_aipw_", fit)]]
  t <- rows[[paste0("est_tmle_", fit)]]; st <- rows[[paste0("se_tmle_", fit)]]
  ok <- is.finite(a) & is.finite(sa) & is.finite(t) & is.finite(st)
  stopifnot(length(ok) == nrow(rows), sum(ok) > 1L)
  d <- paired_cov_diff(a, sa, t, st, truth)
  data.frame(cell_id = rows$cell_id[1], fit = fit, attempted = nrow(rows), n_pairs = d$n,
             cov_tmle = d$cov_b, cov_aipw = d$cov_a, tmle_minus_aipw = d$diff, mcse = d$mcse,
             tmle_only = d$only_b, aipw_only = d$only_a, both = d$both, neither = d$neither,
             sd_est_diff = sd(t[ok] - a[ok]))
}

# Paired difference of two RMSEs (a minus b) on datasets where both estimates exist.
# MCSE by the delta method on the paired squared errors.
paired_rmse_diff <- function(est_a, est_b, truth) {
  ok <- is.finite(est_a) & is.finite(est_b)
  ea2 <- (est_a[ok] - truth)^2; eb2 <- (est_b[ok] - truth)^2
  ra <- sqrt(mean(ea2)); rb <- sqrt(mean(eb2))
  infl <- (ea2 - ra^2) / (2 * ra) - (eb2 - rb^2) / (2 * rb)
  list(n = sum(ok), rmse_a = ra, rmse_b = rb, diff = ra - rb, mcse = stats::sd(infl) / sqrt(sum(ok)))
}

# ---- figure device: fonts embedded when cairo is available --------------------------------
open_pdf <- function(path, width, height, pointsize = 10) {
  if (isTRUE(capabilities("cairo")))
    grDevices::cairo_pdf(path, width = width, height = height, pointsize = pointsize, family = "sans")
  else grDevices::pdf(path, width = width, height = height, pointsize = pointsize)
}

# ---- small formatting helpers for LaTeX output ---------------------------------------------
pct  <- function(x, d = 1) formatC(100 * x, format = "f", digits = d)
num  <- function(x, d = 3) formatC(x, format = "f", digits = d)
snum <- function(x, d = 3) { s <- formatC(x, format = "f", digits = d); ifelse(x > 0, paste0("+", s), s) }
tex_minus <- function(s) gsub("-", "$-$", s, fixed = TRUE)
write_lines <- function(x, path) { con <- file(path, open = "wb"); on.exit(close(con)); writeLines(x, con, sep = "\n") }

# Macro writer: a named character vector -> \newcommand lines (names must be letters only).
write_macros <- function(vals, path, header = NULL) {
  bad <- names(vals)[!grepl("^[A-Za-z]+$", names(vals))]
  if (length(bad)) stop("macro names must contain letters only: ", paste(bad, collapse = ", "))
  if (anyDuplicated(names(vals))) stop("duplicated macro names: ",
                                        paste(unique(names(vals)[duplicated(names(vals))]), collapse = ", "))
  lines <- c(if (!is.null(header)) paste0("% ", header),
             sprintf("\\newcommand{\\%s}{%s}", names(vals), unname(vals)))
  write_lines(lines, path)
}
