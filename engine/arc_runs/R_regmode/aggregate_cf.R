ENGINE  <- Sys.getenv("REGMODE_ENGINE",  "engine")
OUT     <- Sys.getenv("REGMODE_OUT",     "output/sim")
RESULTS <- Sys.getenv("REGMODE_RESULTS", "output/results")
dir.create(RESULTS, showWarnings = FALSE, recursive = TRUE)

CF_ORDER   <- c("AIPW-SL", "AIPW-cf", "TMLE", "TMLE-cf", "TMLE-glm")
CELL_ORDER <- c("cf_ST_fine", "cf_GT05_fine", "cf_ST_k006")
CELL_LABEL <- c(cf_ST_fine = "ST, full res", cf_GT05_fine = "GT delta=.05",
                cf_ST_k006 = "ST, K=6 strata")

files <- list.files(OUT, pattern = "^cf_.*\\.rds$", full.names = TRUE)
if (!length(files)) stop("no cross-fit per-task RDS (cf_*.rds) in ", OUT,
                         " -- run the cf array first (REGMODE_SCEN=cf).")

byid <- list()
for (fp in files) {
  r <- readRDS(fp); id <- r$cell$cell_id
  na <- if (!is.null(r$n_attempt)) r$n_attempt else nrow(r$est)
  if (is.null(byid[[id]])) byid[[id]] <- list(cell = r$cell, est = r$est, se = r$se,
                              ess = r$ess, truth = r$truth, estimators = r$estimators, n_attempt = na)
  else { byid[[id]]$est <- rbind(byid[[id]]$est, r$est)
         byid[[id]]$se  <- rbind(byid[[id]]$se,  r$se)
         byid[[id]]$ess <- c(byid[[id]]$ess, r$ess)
         byid[[id]]$n_attempt <- byid[[id]]$n_attempt + na }
}

rows <- list()
for (id in names(byid)) {
  b <- byid[[id]]; truth <- b$truth; natt <- b$n_attempt
  for (k in seq_along(b$estimators)) {
    e <- b$est[, k]; s <- b$se[, k]; ok <- is.finite(e)
    cov <- if (all(is.na(s))) NA_real_ else mean(abs(e[ok] - truth) <= 1.96 * s[ok], na.rm = TRUE)
    rows[[length(rows) + 1]] <- data.frame(
      cell_id = id, mech = b$cell$mech, delta = b$cell$delta, coarsen_K = b$cell$coarsen_K,
      estimator = b$estimators[k], reps = sum(ok), n_attempt = natt,
      na_rate = 1 - sum(ok) / natt, truth = truth,
      bias = mean(e[ok]) - truth, emp_sd = sd(e[ok]), rmse = sqrt(mean((e[ok] - truth)^2)),
      coverage = cov, mcse_cov = if (is.na(cov)) NA else sqrt(cov * (1 - cov) / sum(ok)),
      stringsAsFactors = FALSE)
  }
}
res <- do.call(rbind, rows)
res$cell_id   <- factor(res$cell_id,   levels = CELL_ORDER)
res$estimator <- factor(res$estimator, levels = CF_ORDER)
res <- res[order(res$cell_id, res$estimator), ]
write.csv(res, file.path(RESULTS, "crossfit_summary.csv"), row.names = FALSE)
cat("wrote", file.path(RESULTS, "crossfit_summary.csv"), "with", nrow(res), "rows\n\n")

cat("CROSS-FIT vs IN-SAMPLE coverage (marginal risk difference, 95% Wald):\n")
show <- res[, c("cell_id", "estimator", "reps", "bias", "rmse", "coverage", "mcse_cov")]
print(format(show, digits = 3), row.names = FALSE)

pdf(file.path(RESULTS, "fig_crossfit.pdf"), width = 9.5, height = 4.4, pointsize = 11)
par(mar = c(7.0, 4.3, 2.6, 0.8), mgp = c(2.5, 0.8, 0), las = 1)
covmat <- sapply(CELL_ORDER, function(cid)
  sapply(CF_ORDER, function(es) {
    v <- res$coverage[res$cell_id == cid & res$estimator == es]; if (length(v)) v[1] else NA
  }))
okabe <- c("AIPW-SL" = "#56B4E9", "AIPW-cf" = "#0072B2", "TMLE" = "#E69F00",
           "TMLE-cf" = "#D55E00", "TMLE-glm" = "#009E73")
bp <- barplot(covmat, beside = TRUE, ylim = c(0, 1), col = okabe[CF_ORDER],
              names.arg = CELL_LABEL[CELL_ORDER], ylab = "95% CI coverage",
              main = "Cross-fit vs in-sample coverage (dashed = 0.95 nominal)")
abline(h = 0.95, lty = 2, col = "grey40"); box()
legend("bottom", inset = c(0, -0.30), xpd = NA, horiz = TRUE, bty = "n",
       fill = okabe[CF_ORDER], legend = CF_ORDER, cex = 0.85)
dev.off()
cat("\nwrote", file.path(RESULTS, "fig_crossfit.pdf"), "\n")
