#!/usr/bin/env Rscript

RES  <- "output/results"
okabe <- c("#0072B2", "#D55E00")

res <- read.csv(file.path(RES, "regmode_summary.csv"), stringsAsFactors = FALSE)
EST_ORDER <- c("Unadjusted", "g-computation", "Subclassification", "IPW", "AIPW",
               "AIPW-SL", "TMLE-glm", "TMLE", "TMLE-gb.01", "TMLE-gb.10")
present <- intersect(EST_ORDER, unique(res$estimator))
pick <- function(mech, delta, outcome, col, ests = present)
  sapply(ests, function(es) {
    v <- res[[col]][res$mech == mech & (is.na(res$delta) | res$delta == delta) &
                    res$outcome == outcome & res$estimator == es & res$eta == 1 &
                    is.infinite(res$coarsen_K)]
    if (length(v)) v[1] else NA
  })
finite_mat <- function(m) any(is.finite(m))

pdf(file.path(RES, "fig_sim_arc.pdf"), width = 12.5, height = 4.4, pointsize = 11)
par(mfrow = c(1, 3), mar = c(7.2, 4.3, 2.6, 0.8), mgp = c(2.6, 0.8, 0), las = 2)

covM <- rbind(ST = pick("ST", NA, "correct", "coverage"), GT = pick("GT", 0.05, "correct", "coverage"))
if (finite_mat(covM)) {
  barplot(covM, beside = TRUE, col = okabe, ylim = c(0, 1.26), yaxt = "n", ylab = "95% CI coverage")
  axis(2, at = seq(0, 1, 0.2))
  abline(h = 0.95, lty = 2, col = "grey40"); box()
  par(las = 1); mtext("(a) Regularity: coverage, ST vs GT", side = 3, line = 0.5, font = 1); par(las = 2)
  legend("topright", bty = "n", cex = 0.85, fill = okabe,
         legend = c("Sample-treatment", "Generate-treatment (delta=.05)"))
}
rmseM <- rbind(correct = pick("GT", 0.05, "correct", "rmse"), wrong = pick("GT", 0.05, "wrong", "rmse"))
if (finite_mat(rmseM)) {
  barplot(rmseM, beside = TRUE, col = okabe, density = c(-1, 30), angle = c(0, 45),
          ylim = c(0, max(rmseM, na.rm = TRUE) * 1.12), ylab = "RMSE (marginal risk difference)"); box()
  par(las = 1); mtext("(b) Projection: RMSE, correct vs wrong", side = 3, line = 0.5, font = 1); par(las = 2)
  legend("topright", bty = "n", cex = 0.85, fill = okabe, density = c(-1, 30), angle = c(0, 45),
         legend = c("Outcome model correct", "Outcome model wrong"))
}
gmin <- c(0.10, 0.025, 0.01)
gbBias <- function(mech, delta) abs(c(pick(mech, delta, "correct", "bias")["TMLE-gb.10"],
  pick(mech, delta, "correct", "bias")["TMLE"], pick(mech, delta, "correct", "bias")["TMLE-gb.01"]))
bST <- gbBias("ST", NA); bGT <- gbBias("GT", 0.05)
if (any(is.finite(c(bST, bGT)))) {
  ymax <- max(0.01, max(c(bST, bGT), na.rm = TRUE)) * 1.15
  plot(gmin, bST, log = "x", type = "b", pch = 19, lwd = 2, col = okabe[2], ylim = c(0, ymax),
       xlab = expression(paste("Propensity floor  ", g[min], "  (log)")),
       ylab = "|bias| of super-learner TMLE"); box()
  lines(gmin, bGT, type = "b", pch = 1, lty = 2, lwd = 2, col = okabe[1])
  par(las = 1); mtext("(c) Boundary: TMLE bias vs positivity floor", side = 3, line = 0.5, font = 1); par(las = 2)
  legend("topright", bty = "n", cex = 0.85, col = okabe[c(2, 1)], lty = c(1, 2), pch = c(19, 1), lwd = 2,
         legend = c("Sample-treatment", "Generate-treatment (delta=.05)"))
}
dev.off(); cat("wrote", file.path(RES, "fig_sim_arc.pdf"), "\n")

cf <- read.csv(file.path(RES, "crossfit_summary.csv"), stringsAsFactors = FALSE)
CF_ORDER   <- c("AIPW-SL", "AIPW-cf", "TMLE", "TMLE-cf", "TMLE-glm")
CELL_ORDER <- c("cf_ST_fine", "cf_GT05_fine", "cf_ST_k006")
CELL_LABEL <- c(cf_ST_fine = "ST, full res", cf_GT05_fine = "GT delta=.05", cf_ST_k006 = "ST, K=6 strata")
covmat <- sapply(CELL_ORDER, function(cid)
  sapply(CF_ORDER, function(es) { v <- cf$coverage[cf$cell_id == cid & cf$estimator == es]; if (length(v)) v[1] else NA }))
cfcol <- c("AIPW-SL" = "#56B4E9", "AIPW-cf" = "#0072B2", "TMLE" = "#E69F00", "TMLE-cf" = "#D55E00", "TMLE-glm" = "#009E73")
pdf(file.path(RES, "fig_crossfit.pdf"), width = 9.5, height = 4.4, pointsize = 11)
par(mar = c(7.0, 4.3, 2.6, 0.8), mgp = c(2.5, 0.8, 0), las = 1)
barplot(covmat, beside = TRUE, ylim = c(0, 1), col = cfcol[CF_ORDER], names.arg = CELL_LABEL[CELL_ORDER],
        ylab = "95% CI coverage", main = "Cross-fit vs in-sample coverage (dashed = 0.95 nominal)")
abline(h = 0.95, lty = 2, col = "grey40"); box()
legend("bottom", inset = c(0, -0.30), xpd = NA, horiz = TRUE, bty = "n",
       fill = cfcol[CF_ORDER], legend = CF_ORDER, cex = 0.85)
dev.off(); cat("wrote", file.path(RES, "fig_crossfit.pdf"), "\n")

source("engine/make_granularity_fig.R")
if (file.exists("data/rhc.rds")) {
  source("engine/oracle_diagnostic.R")
} else {
  cat("skipped fig_oracle: build data/rhc.rds first with data-raw/prepare_rhc.R\n")
}
