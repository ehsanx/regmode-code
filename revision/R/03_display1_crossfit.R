#!/usr/bin/env Rscript
# Display 1: interval calibration of the flexible estimators in the three cross-fit settings.
# In-sample and out-of-fold estimates are paired by simulated dataset (same row of the records).
#
#   Rscript revision/R/03_display1_crossfit.R [--in revision/inputs] [--out revision/generated]
#
# Writes display1_performance.csv, display1_paired.csv, display1_estimators.csv,
# display1_designs.csv, coverage_curve.csv,
# coverage_curve_summary.csv, fig_display1.pdf, fig_coverage_curve.pdf, table_display1.tex,
# table_display1_supp.tex.

source(file.path(Sys.getenv("REVISION_DIR", "revision"), "R", "00_common.R"))
opt <- parse_args(list(`in` = file.path(revision_dir(), "inputs"), out = file.path(revision_dir(), "generated")))
ensure_dir(opt$out)

cells <- read.csv(file.path(opt$`in`, "cells.csv"), stringsAsFactors = FALSE)
rec   <- read_csv_gz(file.path(opt$`in`, "records_crossfit.csv.gz"))

CELL_ORDER <- c("cf_ST_fine", "cf_GT05_fine", "cf_ST_k006")
CELL_LABEL <- c(cf_ST_fine   = "Recorded treatment, full resolution",
                cf_GT05_fine = "Generated treatment (floor 0.05), full resolution",
                cf_ST_k006   = "Recorded treatment, six strata")
ARMS <- data.frame(
  key    = c("tmle_sl", "tmle_cf", "aipw_sl", "aipw_cf", "tmle_glm"),
  family = c("TMLE", "TMLE", "AIPW", "AIPW", "TMLE, logistic"),
  fit    = c("in-sample", "out-of-fold", "in-sample", "out-of-fold", "logistic reference"),
  stringsAsFactors = FALSE)

# ---- performance of every arm in every setting -------------------------------------------
rows <- list()
for (id in CELL_ORDER) {
  r <- rec[rec$cell_id == id, ]; truth <- cells$truth[cells$cell_id == id]
  for (i in seq_len(nrow(ARMS))) {
    k <- ARMS$key[i]; e <- r[[paste0("est_", k)]]; s <- r[[paste0("se_", k)]]
    p <- perf(e, s, truth)
    ok <- is.finite(e)
    # retrospective diagnostic: same point estimates, reported SE replaced by the empirical SD
    p$cov_emp_sd <- mean(abs(e[ok] - truth) <= Z975 * p$emp_sd)
    rows[[length(rows) + 1L]] <- cbind(
      data.frame(cell_id = id, setting = CELL_LABEL[[id]], key = k, family = ARMS$family[i],
                 fit = ARMS$fit[i], truth = truth, stringsAsFactors = FALSE),
      as.data.frame(p))
  }
}
perf_tab <- do.call(rbind, rows); rownames(perf_tab) <- NULL
write_csv_plain(perf_tab, file.path(opt$out, "display1_performance.csv"))

# ---- paired out-of-fold minus in-sample coverage, by dataset ------------------------------
prs <- list()
for (id in CELL_ORDER) {
  r <- rec[rec$cell_id == id, ]; truth <- cells$truth[cells$cell_id == id]
  for (fam in c("TMLE", "AIPW")) {
    a <- if (fam == "TMLE") "tmle_sl" else "aipw_sl"; b <- if (fam == "TMLE") "tmle_cf" else "aipw_cf"
    d <- paired_cov_diff(r[[paste0("est_", a)]], r[[paste0("se_", a)]],
                         r[[paste0("est_", b)]], r[[paste0("se_", b)]], truth)
    prs[[length(prs) + 1L]] <- cbind(
      data.frame(cell_id = id, setting = CELL_LABEL[[id]], family = fam, in_sample = a, out_of_fold = b,
                 stringsAsFactors = FALSE), as.data.frame(d))
  }
}
paired <- do.call(rbind, prs); rownames(paired) <- NULL
names(paired)[names(paired) == "cov_a"] <- "cov_in_sample"
names(paired)[names(paired) == "cov_b"] <- "cov_out_of_fold"
names(paired)[names(paired) == "diff"]  <- "gain"          # out-of-fold minus in-sample
names(paired)[names(paired) == "only_a"] <- "covered_in_sample_only"
names(paired)[names(paired) == "only_b"] <- "covered_out_of_fold_only"
write_csv_plain(paired, file.path(opt$out, "display1_paired.csv"))

# Post hoc contrasts at full resolution. Two independent sets of seeds,
# with TMLE and AIPW paired within a design. Use sample variance for MCSEs.
full <- setNames(lapply(CELL_ORDER[1:2], function(id) rec[rec$cell_id == id, ]), c("ST", "GT"))
seeds <- function(x) c(x$seed_data, x$seed_fit)
targets <- cells$truth[match(CELL_ORDER[1:2], cells$cell_id)]
stopifnot(all(is.finite(targets)), targets[1] == targets[2],
          !length(intersect(seeds(full$ST), seeds(full$GT))))
ep <- do.call(rbind, lapply(full, compare_estimators, truth = targets[1], fit = "cf"))
write_csv_plain(ep, file.path(opt$out, "display1_estimators.csv"))

coverage_scores <- function(rows) {
  score <- function(key) {
    e <- rows[[paste0("est_", key)]]; s <- rows[[paste0("se_", key)]]
    hit <- abs(e - targets[1]) <= Z975 * s
    ifelse(is.finite(e) & is.finite(s), as.numeric(hit), NA_real_)
  }
  t <- score("tmle_cf"); a <- score("aipw_cf")
  data.frame(tmle = t, aipw = a, tmle_minus_aipw = t - a)
}
scores <- lapply(full, coverage_scores)
designs <- do.call(rbind, lapply(names(scores$ST), function(key) {
  x <- na.omit(scores$ST[[key]]); y <- na.omit(scores$GT[[key]])
  stopifnot(length(x) > 1L, length(y) > 1L)
  data.frame(key = key, n_ST = length(x), n_GT = length(y), ST = mean(x), GT = mean(y),
             gt_minus_st = mean(y) - mean(x), mcse = sqrt(var(x)/length(x) + var(y)/length(y)))
}))
interaction <- subset(designs, key == "tmle_minus_aipw")
stopifnot(abs(interaction$gt_minus_st - diff(ep$tmle_minus_aipw)) < 1e-12,
          abs(interaction$mcse - sqrt(sum(ep$mcse^2))) < 1e-12)
write_csv_plain(designs, file.path(opt$out, "display1_designs.csv"))

# ---- coverage as a function of the value that is scored ------------------------------------
# For the saved intervals of one arm, c(x) = share of intervals that contain x. At x = design truth
# this is the reported coverage. Under sampled treatment at full resolution every x in the
# identification interval is the truth of some generator that gives the simulated data exactly the
# same law, so max_x c(x) is the largest coverage these intervals could have had under any of them.
# c is piecewise constant and its maximum is attained at a lower endpoint of some interval.
curve_half_width <- 0.10; curve_step <- 0.0005
curve_rows <- list(); summ_rows <- list()
for (id in CELL_ORDER) {
  r <- rec[rec$cell_id == id, ]; truth <- cells$truth[cells$cell_id == id]
  off <- seq(-curve_half_width, curve_half_width, by = curve_step)
  for (k in ARMS$key) {
    e <- r[[paste0("est_", k)]]; s <- r[[paste0("se_", k)]]; ok <- is.finite(e) & is.finite(s)
    lo <- e[ok] - Z975 * s[ok]; hi <- e[ok] + Z975 * s[ok]
    cov_at <- function(x) mean(lo <= x & x <= hi)
    at_lo <- vapply(lo, cov_at, 0); j <- which.max(at_lo)
    seg_hi <- min(hi[lo <= lo[j] & lo[j] <= hi])
    # Post hoc family: two out-of-fold methods in the sampled, full-resolution cell.
    # At any fixed x its binomial count is bounded by the scan maximum. Applying
    # a monotone upper limit to the maximum is conservative for the supremum.
    peak <- sum(lo <= lo[j] & lo[j] <= hi)
    upper <- NA_real_
    if (id == "cf_ST_fine" && k %in% c("tmle_cf", "aipw_cf")) {
      stopifnot(all(ok), !anyDuplicated(r$seed_data))
      upper <- if (peak == length(lo)) 1 else qbeta(0.975, peak + 1, length(lo) - peak)
      stopifnot(upper >= at_lo[j],
                abs(upper - binom.test(peak, length(lo), alternative = "less",
                                      conf.level = 0.975)$conf.int[2]) < 1e-12)
    }
    ratio <- sqrt(mean(s[ok]^2)) / sd(e[ok])
    summ_rows[[length(summ_rows) + 1L]] <- data.frame(
      cell_id = id, key = k, n = sum(ok), truth = truth, coverage_at_truth = cov_at(truth),
      max_count = peak, max_coverage = at_lo[j], simultaneous_upper = upper,
      argmax_from = lo[j], argmax_to = seg_hi,
      argmax_mid_minus_truth = (lo[j] + seg_hi) / 2 - truth,
      mean_length = mean(hi - lo), max_length = max(hi - lo),
      share_longer_than_0p05 = mean(hi - lo >= 0.05),
      se_ratio = ratio, normal_coverage_zero_bias = 2 * pnorm(Z975 * ratio) - 1,
      stringsAsFactors = FALSE)
    curve_rows[[length(curve_rows) + 1L]] <- data.frame(
      cell_id = id, key = k, offset = off, coverage = vapply(truth + off, cov_at, 0), stringsAsFactors = FALSE)
  }
}
curve_summary <- do.call(rbind, summ_rows); curve <- do.call(rbind, curve_rows)
stopifnot(all(abs(curve_summary$coverage_at_truth -
                  perf_tab$coverage[match(paste(curve_summary$cell_id, curve_summary$key),
                                          paste(perf_tab$cell_id, perf_tab$key))]) < 1e-12))
write_csv_plain(curve_summary, file.path(opt$out, "coverage_curve_summary.csv"))
write_csv_plain(curve, file.path(opt$out, "coverage_curve.csv"))

open_pdf(file.path(opt$out, "fig_coverage_curve.pdf"), width = 7.8, height = 3.5, pointsize = 10)
layout(matrix(c(1, 2, 3, 3), nrow = 2, byrow = TRUE), heights = c(1, 0.12))
curve_panel <- function(id, main) {
  par(mar = c(4.0, 4.2, 2.1, 0.7), mgp = c(2.6, 0.7, 0), las = 1)
  truth <- cells$truth[cells$cell_id == id]
  plot(NA, xlim = truth + c(-0.08, 0.08), ylim = c(0, 100), xlab = "Value scored (risk difference)",
       ylab = "Intervals containing the value (%)", bty = "l")
  abline(h = 95, lty = 2, col = "grey35"); abline(v = truth, col = "grey60")
  sty <- list(tmle_glm = c("#6E6E6E", 3), aipw_sl = c("#0072B2", 2), tmle_sl = c("#D55E00", 2),
              aipw_cf = c("#0072B2", 1), tmle_cf = c("#D55E00", 1))
  for (k in names(sty)) {
    w <- curve$cell_id == id & curve$key == k
    lines(truth + curve$offset[w], 100 * curve$coverage[w], col = sty[[k]][1], lty = as.integer(sty[[k]][2]),
          lwd = if (sty[[k]][2] == "1") 1.6 else 1.1)
  }
  mtext(main, side = 3, line = 0.5, adj = 0, cex = 0.82, font = 2)
  mtext("design truth", side = 3, at = truth, line = -0.9, cex = 0.66, col = "grey35")
}
curve_panel("cf_ST_fine", "A. Recorded treatment, full resolution")
curve_panel("cf_GT05_fine", "B. Generated treatment (floor 0.05), full resolution")
par(mar = c(0, 0, 0, 0)); plot.new()
legend("center", horiz = TRUE, bty = "n", cex = 0.92, lwd = c(1.6, 1.1, 1.6, 1.1, 1.1), lty = c(1, 2, 1, 2, 3), xpd = NA,
       col = c("#D55E00", "#D55E00", "#0072B2", "#0072B2", "#6E6E6E"),
       legend = c("TMLE, out-of-fold", "TMLE, in-sample", "AIPW, out-of-fold", "AIPW, in-sample", "TMLE, logistic"),
       text.width = c(0.15, 0.14, 0.15, 0.14, 0.13))
invisible(dev.off())

# ---- figure ---------------------------------------------------------------------------------
col_fam <- c(TMLE = "#D55E00", AIPW = "#0072B2", "TMLE, logistic" = "#6E6E6E")
open_pdf(file.path(opt$out, "fig_display1.pdf"), width = 7.8, height = 3.75, pointsize = 10)
layout(matrix(c(1, 2, 3, 3), nrow = 2, byrow = TRUE), heights = c(1, 0.11))
xoff <- c(tmle_sl = -0.30, tmle_cf = -0.16, aipw_sl = 0.02, aipw_cf = 0.16, tmle_glm = 0.32)
pch_of <- c(tmle_sl = 1, tmle_cf = 16, aipw_sl = 0, aipw_cf = 15, tmle_glm = 18)
draw_panel <- function(value, lo, hi, ylim, ylab, ref, main, yat, ylabels = yat) {
  par(mar = c(4.0, 4.2, 2.1, 0.7), mgp = c(2.7, 0.7, 0), las = 1)
  plot(NA, xlim = c(0.5, 3.5), ylim = ylim, xaxt = "n", yaxt = "n", xlab = "", ylab = ylab)
  axis(2, at = yat, labels = ylabels)
  abline(h = ref, lty = 2, col = "grey35")
  abline(v = c(1.5, 2.5), col = "grey88")
  for (j in seq_along(CELL_ORDER)) for (i in seq_len(nrow(ARMS))) {
    k <- ARMS$key[i]; w <- perf_tab$cell_id == CELL_ORDER[j] & perf_tab$key == k
    x <- j + xoff[[k]]; cl <- col_fam[[ARMS$family[i]]]
    segments(x, lo[w], x, hi[w], col = cl, lwd = 1.1)
    points(x, value[w], pch = pch_of[[k]], col = cl, cex = if (k == "tmle_glm") 1.5 else 1.35, lwd = 1.3)
  }
  for (j in seq_along(CELL_ORDER)) for (pr in list(c("tmle_sl", "tmle_cf"), c("aipw_sl", "aipw_cf"))) {
    w1 <- perf_tab$cell_id == CELL_ORDER[j] & perf_tab$key == pr[1]
    w2 <- perf_tab$cell_id == CELL_ORDER[j] & perf_tab$key == pr[2]
    if (abs(value[w2] - value[w1]) > 0.10 * diff(ylim))
      arrows(j + xoff[[pr[1]]] + 0.035, value[w1], j + xoff[[pr[2]]] - 0.035, value[w2],
             length = 0.05, col = "grey45", lwd = 0.9)
  }
  mtext(c("Recorded treatment", "Generated treatment", "Recorded treatment"), side = 1, at = 1:3,
        line = 0.55, cex = 0.74)
  mtext(c("full resolution", "full resolution", "six strata"), side = 1, at = 1:3, line = 1.6, cex = 0.74)
  mtext(c("", "floor 0.05", ""), side = 1, at = 1:3, line = 2.65, cex = 0.74)
  mtext(main, side = 3, line = 0.5, adj = 0, cex = 0.82, font = 2)
}
cv <- 100 * perf_tab$coverage; cm <- 100 * perf_tab$mcse_cov
draw_panel(cv, pmax(cv - 1.96 * cm, 0), pmin(cv + 1.96 * cm, 100), c(0, 100),
           "Coverage of nominal 95% intervals (%)", 95, "A. Interval coverage", seq(0, 100, 20))
sr <- perf_tab$se_ratio; sm <- perf_tab$mcse_se_ratio
draw_panel(sr, sr - 1.96 * sm, sr + 1.96 * sm, c(0, 1.25),
           "RMS reported SE / empirical SD", 1, "B. Reported versus empirical uncertainty", seq(0, 1.25, 0.25))
par(mar = c(0, 0, 0, 0)); plot.new()
legend("center", horiz = TRUE, bty = "n", cex = 0.95, pt.cex = 1.3, pt.lwd = 1.3, xpd = NA,
       pch = c(1, 16, 0, 15, 18), col = col_fam[c("TMLE", "TMLE", "AIPW", "AIPW", "TMLE, logistic")],
       legend = c("TMLE, in-sample", "TMLE, out-of-fold", "AIPW, in-sample", "AIPW, out-of-fold",
                  "TMLE, logistic nuisances"), text.width = c(0.15, 0.16, 0.15, 0.16, 0.2))
invisible(dev.off())

# ---- main-text table ------------------------------------------------------------------------
g <- function(id, key, v) perf_tab[[v]][perf_tab$cell_id == id & perf_tab$key == key]
tab <- c(
  "\\begin{tabular}{@{}llcccccccc@{}}", "\\toprule",
  " & & \\multicolumn{2}{c}{Coverage (\\%)} & Change in pp & \\multicolumn{5}{c}{Out-of-fold fits} \\\\",
  "\\cmidrule(lr){3-4}\\cmidrule(lr){5-5}\\cmidrule(l){6-10}",
  "Design & Estimator & In-sample & Out-of-fold & Out-of-fold minus & Bias & SD & RMS SE & SE/SD & Misses \\\\",
  " & & & & in-sample (MCSE) & (pp) & (pp) & (pp) & & below / above \\\\", "\\midrule")
for (id in CELL_ORDER) for (fam in c("TMLE", "AIPW")) {
  a <- if (fam == "TMLE") "tmle_sl" else "aipw_sl"; b <- if (fam == "TMLE") "tmle_cf" else "aipw_cf"
  pw <- paired[paired$cell_id == id & paired$family == fam, ]
  lab <- if (fam == "TMLE") c(cf_ST_fine = "ST, full", cf_GT05_fine = "GT, full",
                              cf_ST_k006 = "ST, six strata")[[id]] else ""
  tab <- c(tab, sprintf("%s & %s & %s & %s & %s (%s) & %s & %s & %s & %s & %d / %d \\\\",
    lab, fam, pct(g(id, a, "coverage")), pct(g(id, b, "coverage")),
    tex_minus(snum(100 * pw$gain, 1)), num(100 * pw$mcse, 1),
    tex_minus(snum(100 * g(id, b, "bias"), 2)), num(100 * g(id, b, "emp_sd"), 2),
    num(100 * g(id, b, "rms_se"), 2), num(g(id, b, "se_ratio"), 2), g(id, b, "miss_below"), g(id, b, "miss_above")))
  if (fam == "AIPW" && id != tail(CELL_ORDER, 1)) tab <- c(tab, "\\addlinespace")
}
tab <- c(tab, "\\bottomrule", "\\end{tabular}")
write_lines(tab, file.path(opt$out, "table_display1.tex"))

# ---- supplement table: every arm, with Monte Carlo SEs --------------------------------------
sup <- c(
  "\\begin{tabular}{@{}lrrrrrrrr@{}}", "\\toprule",
  "Arm & $J$ & Bias & SD & RMS SE & SE/SD & Coverage, \\% & Below / & Coverage, \\%, \\\\",
  " & & (MCSE) & (MCSE) & & (MCSE) & (MCSE) & above & empirical SD \\\\", "\\midrule")
arm_lab <- c(tmle_sl = "TMLE, in-sample", tmle_cf = "TMLE, out-of-fold", aipw_sl = "AIPW, in-sample",
             aipw_cf = "AIPW, out-of-fold", tmle_glm = "TMLE, logistic")
cell_long <- c(cf_ST_fine = "Recorded treatment, full resolution", cf_GT05_fine = "Generated treatment (floor 0.05), full resolution",
               cf_ST_k006 = "Recorded treatment, six strata")
for (id in CELL_ORDER) {
  sup <- c(sup, sprintf("\\multicolumn{9}{@{}l}{\\emph{%s} (\\texttt{%s})} \\\\", cell_long[[id]], gsub("_", "\\_", id, fixed = TRUE)))
  for (k in ARMS$key) {
    sup <- c(sup, sprintf("\\quad %s & %d & %s (%s) & %s (%s) & %s & %s (%s) & %s (%s) & %d / %d & %s \\\\",
      arm_lab[[k]], g(id, k, "n_cov"),
      tex_minus(snum(100 * g(id, k, "bias"), 2)), num(100 * g(id, k, "mcse_bias"), 2),
      num(100 * g(id, k, "emp_sd"), 2), num(100 * g(id, k, "mcse_emp_sd"), 2),
      num(100 * g(id, k, "rms_se"), 2),
      num(g(id, k, "se_ratio"), 2), num(g(id, k, "mcse_se_ratio"), 2),
      pct(g(id, k, "coverage")), num(100 * g(id, k, "mcse_cov"), 1),
      g(id, k, "miss_below"), g(id, k, "miss_above"), pct(g(id, k, "cov_emp_sd"))))
  }
  if (id != tail(CELL_ORDER, 1)) sup <- c(sup, "\\addlinespace")
}
sup <- c(sup, "\\bottomrule", "\\end{tabular}")
write_lines(sup, file.path(opt$out, "table_display1_supp.tex"))

show <- perf_tab[c("cell_id", "key", "n_cov", "bias", "emp_sd", "mean_se", "rms_se", "se_ratio",
                   "coverage", "miss_below", "miss_above", "cov_emp_sd")]
print(format(show, digits = 4), row.names = FALSE)
print(format(paired[c("cell_id", "family", "n", "cov_in_sample", "cov_out_of_fold", "gain", "mcse",
                      "covered_in_sample_only", "covered_out_of_fold_only")], digits = 4), row.names = FALSE)
print(format(curve_summary[c("cell_id", "key", "coverage_at_truth", "max_coverage", "argmax_mid_minus_truth",
                             "mean_length", "max_length", "se_ratio", "normal_coverage_zero_bias")], digits = 4),
      row.names = FALSE)
cat("wrote Display 1 products to", opt$out, "\n")
