#!/usr/bin/env Rscript
# Display 2: RMSE and interval coverage of seven estimators in four full-resolution cells of the
# main experiment (sampled / generated treatment x additive / nonlinear outcome surface).
# Paired contrasts use the datasets on which both estimators returned an estimate.
#
#   Rscript revision/R/04_display2_rankings.R [--in revision/inputs] [--out revision/generated]
#
# Writes display2_performance.csv, display2_paired_rmse.csv, fig_display2.pdf, table_display2.tex.

source(file.path(Sys.getenv("REVISION_DIR", "revision"), "R", "00_common.R"))
opt <- parse_args(list(`in` = file.path(revision_dir(), "inputs"), out = file.path(revision_dir(), "generated")))
ensure_dir(opt$out)

cells <- read.csv(file.path(opt$`in`, "cells.csv"), stringsAsFactors = FALSE)
rec   <- read_csv_gz(file.path(opt$`in`, "records_main.csv.gz"))

CELLS <- c("c01", "c02", "c05", "c10")
CELL_HEAD <- c(c01 = "ST, additive", c02 = "ST, nonlinear", c05 = "GT, additive", c10 = "GT, nonlinear")
KEYS <- c("unadj", "gcomp", "ipw", "aipw", "tmle_glm", "aipw_sl", "tmle_sl")

# guard: the four cells are the intended designs
chk <- cells[match(CELLS, cells$cell_id), ]
stopifnot(identical(chk$mech, c("ST", "ST", "GT", "GT")),
          identical(chk$outcome, c("correct", "wrong", "correct", "wrong")),
          all(chk$eta == 1), all(is.infinite(chk$coarsen_K)),
          isTRUE(all.equal(chk$delta[3:4], c(0.05, 0.05))))

rows <- list()
for (id in CELLS) {
  r <- rec[rec$cell_id == id, ]; truth <- cells$truth[cells$cell_id == id]
  for (k in KEYS) {
    p <- perf(r[[paste0("est_", k)]], r[[paste0("se_", k)]], truth)
    rows[[length(rows) + 1L]] <- cbind(
      data.frame(cell_id = id, design = CELL_HEAD[[id]], key = k, estimator = EST_PAPER[[k]],
                 truth = truth, stringsAsFactors = FALSE), as.data.frame(p))
  }
}
perf_tab <- do.call(rbind, rows); rownames(perf_tab) <- NULL
perf_tab$rmse_rank <- stats::ave(perf_tab$rmse, perf_tab$cell_id, FUN = rank)
write_csv_plain(perf_tab, file.path(opt$out, "display2_performance.csv"))

# ---- paired RMSE contrasts: every estimator minus flexible TMLE, and g-computation minus each ----
prs <- list()
for (id in CELLS) {
  r <- rec[rec$cell_id == id, ]; truth <- cells$truth[cells$cell_id == id]
  for (pair in list(c("gcomp", "tmle_sl"), c("gcomp", "aipw_sl"), c("gcomp", "tmle_glm"),
                    c("gcomp", "aipw"), c("gcomp", "ipw"), c("unadj", "gcomp"),
                    c("aipw_sl", "tmle_sl"), c("tmle_glm", "tmle_sl"))) {
    d <- paired_rmse_diff(r[[paste0("est_", pair[1])]], r[[paste0("est_", pair[2])]], truth)
    prs[[length(prs) + 1L]] <- cbind(
      data.frame(cell_id = id, design = CELL_HEAD[[id]], a = pair[1], b = pair[2],
                 stringsAsFactors = FALSE), as.data.frame(d))
  }
}
paired <- do.call(rbind, prs); rownames(paired) <- NULL
paired$z <- paired$diff / paired$mcse
write_csv_plain(paired, file.path(opt$out, "display2_paired_rmse.csv"))

# ---- main-text table: RMSE (pp) / coverage (%) -----------------------------------------------
g <- function(id, key, v) perf_tab[[v]][perf_tab$cell_id == id & perf_tab$key == key]
tab <- c("\\begin{tabular}{@{}lcccc@{}}", "\\toprule",
         " & \\multicolumn{2}{c}{Recorded treatment (ST)} & \\multicolumn{2}{c}{Generated treatment (GT), floor 0.05} \\\\",
         "\\cmidrule(lr){2-3}\\cmidrule(l){4-5}",
         "Estimator & Additive (c01) & Nonlinear (c02) & Additive (c05) & Nonlinear (c10) \\\\",
         "\\midrule")
for (k in KEYS) {
  cellsk <- vapply(CELLS, function(id) sprintf("%s / %s", num(100 * g(id, k, "rmse"), 2), pct(g(id, k, "coverage"))), "")
  tab <- c(tab, sprintf("%s & %s \\\\", EST_PAPER[[k]], paste(cellsk, collapse = " & ")))
  if (k == "unadj" || k == "tmle_glm") tab <- c(tab, "\\addlinespace")
}
tab <- c(tab, "\\midrule",
         sprintf("Design truth $\\psi^{*}$ & %s \\\\", paste(num(chk$truth, 4), collapse = " & ")),
         "\\bottomrule", "\\end{tabular}")
write_lines(tab, file.path(opt$out, "table_display2.tex"))

# ---- supplement table: bias, SD, RMSE, coverage with MCSEs and denominators --------------------
CELL_LONG <- c(c01 = "Recorded treatment, additive outcome model", c02 = "Recorded treatment, nonlinear outcome model",
               c05 = "Generated treatment (floor 0.05), additive outcome model",
               c10 = "Generated treatment (floor 0.05), nonlinear outcome model")
group_row <- function(id, ncol) sprintf("\\multicolumn{%d}{@{}l}{\\emph{%s} (\\texttt{%s})} \\\\", ncol, CELL_LONG[[id]], id)
sup <- c("\\begin{tabular}{@{}lrrrrrr@{}}", "\\toprule",
         "Estimator & $J_{\\mathrm{est}}$ / $J_{\\mathrm{CI}}$ & Bias (MCSE) & SD (MCSE) & RMSE (MCSE) & Coverage (MCSE) & Below / above \\\\",
         " & & (pp) & (pp) & (pp) & (\\%) & (count) \\\\", "\\midrule")
for (id in CELLS) {
  sup <- c(sup, group_row(id, 7L))
  for (k in KEYS) {
    sup <- c(sup, sprintf("\\quad %s & %d / %d & %s (%s) & %s (%s) & %s (%s) & %s (%s) & %d / %d \\\\",
      EST_PAPER[[k]], g(id, k, "n_est"), g(id, k, "n_cov"),
      tex_minus(snum(100 * g(id, k, "bias"), 2)), num(100 * g(id, k, "mcse_bias"), 2),
      num(100 * g(id, k, "emp_sd"), 2), num(100 * g(id, k, "mcse_emp_sd"), 2),
      num(100 * g(id, k, "rmse"), 2), num(100 * g(id, k, "mcse_rmse"), 2),
      pct(g(id, k, "coverage")), num(100 * g(id, k, "mcse_cov"), 1),
      g(id, k, "miss_below"), g(id, k, "miss_above")))
  }
  if (id != tail(CELLS, 1)) sup <- c(sup, "\\addlinespace")
}
sup <- c(sup, "\\bottomrule", "\\end{tabular}")
write_lines(sup, file.path(opt$out, "table_display2_supp.tex"))

# paired-contrast table for the supplement
pt <- c("\\begin{tabular}{@{}lrrrr@{}}", "\\toprule",
        "Contrast (first minus second) & Common $J$ & RMSE, first & RMSE, second & Difference (MCSE) \\\\",
        " & & (pp) & (pp) & (pp) \\\\", "\\midrule")
for (id in CELLS) {
  w <- paired[paired$cell_id == id, ]
  pt <- c(pt, group_row(id, 5L))
  for (i in seq_len(nrow(w))) {
    pt <- c(pt, sprintf("\\quad %s $-$ %s & %d & %s & %s & %s (%s) \\\\",
      EST_PAPER[[w$a[i]]], EST_PAPER[[w$b[i]]], w$n[i], num(100 * w$rmse_a[i], 3), num(100 * w$rmse_b[i], 3),
      tex_minus(snum(100 * w$diff[i], 3)), num(100 * w$mcse[i], 3)))
  }
  if (id != tail(CELLS, 1)) pt <- c(pt, "\\addlinespace")
}
pt <- c(pt, "\\bottomrule", "\\end{tabular}")
write_lines(pt, file.path(opt$out, "table_display2_paired_supp.tex"))

# ---- figure: RMSE by estimator, additive versus nonlinear outcome surface, under ST and GT ----
open_pdf(file.path(opt$out, "fig_display2.pdf"), width = 7.8, height = 3.5, pointsize = 10)
layout(matrix(c(1, 2), nrow = 1), widths = c(1.42, 1))
ylab <- rev(EST_PAPER[KEYS]); ypos <- seq_along(KEYS)
xmax <- 6.2
panel <- function(id_add, id_non, main, show_labels) {
  par(mar = c(3.6, if (show_labels) 10.2 else 0.8, 2.0, 0.8), mgp = c(2.3, 0.7, 0), las = 1)
  plot(NA, xlim = c(0, xmax), ylim = c(0.5, length(KEYS) + 0.5), yaxt = "n", xlab = "RMSE (percentage points)", ylab = "")
  abline(h = ypos, col = "grey90"); abline(h = c(2.5, 6.5), col = "grey70", lty = 3)
  if (show_labels) axis(2, at = ypos, labels = ylab, tick = FALSE, cex.axis = 0.95)
  for (i in seq_along(KEYS)) {
    k <- rev(KEYS)[i]
    ra <- 100 * g(id_add, k, "rmse"); rn <- 100 * g(id_non, k, "rmse")
    hl <- k %in% c("gcomp", "tmle_sl")
    segments(ra, i, rn, i, col = if (hl) "grey25" else "grey60", lwd = if (hl) 1.6 else 1)
    points(ra, i, pch = 16, col = "#0072B2", cex = 1.45)
    points(rn, i, pch = 2,  col = "#D55E00", cex = 1.3, lwd = 1.5)
  }
  mtext(main, side = 3, line = 0.5, adj = 0, cex = 0.82, font = 2)
}
panel("c01", "c02", "A. Recorded treatment", TRUE)
panel("c05", "c10", "B. Generated treatment, floor 0.05", FALSE)
legend("bottomright", bty = "n", cex = 0.9, pch = c(16, 2), col = c("#0072B2", "#D55E00"), pt.cex = c(1.4, 1.25),
       pt.lwd = 1.5, legend = c("Additive outcome", "Nonlinear outcome"), inset = c(0.01, 0.03))
invisible(dev.off())

print(format(perf_tab[c("cell_id", "key", "n_est", "n_cov", "bias", "emp_sd", "rmse", "mcse_rmse", "coverage", "rmse_rank")],
             digits = 4), row.names = FALSE)
print(format(paired[c("cell_id", "a", "b", "n", "rmse_a", "rmse_b", "diff", "mcse", "z")], digits = 4), row.names = FALSE)
cat("wrote Display 2 products to", opt$out, "\n")
