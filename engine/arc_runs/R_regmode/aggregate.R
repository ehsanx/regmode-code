ENGINE  <- Sys.getenv("REGMODE_ENGINE",  "engine")
OUT     <- Sys.getenv("REGMODE_OUT",     "output/sim")
RESULTS <- Sys.getenv("REGMODE_RESULTS", "output/results")
dir.create(RESULTS, showWarnings = FALSE, recursive = TRUE)
source(file.path(ENGINE, "scenarios.R"))

EST_ORDER <- c("Unadjusted","g-computation","Matching","IPW","AIPW",
               "AIPW-SL","TMLE-glm","TMLE","TMLE-gb.01","TMLE-gb.10")

files <- list.files(OUT, pattern = "\\.rds$", full.names = TRUE)
if (!length(files)) stop("no per-task RDS in ", OUT)

byid <- list()
for (fp in files) {
  r <- readRDS(fp); id <- r$cell$cell_id
  na <- if (!is.null(r$n_attempt)) r$n_attempt else nrow(r$est)
  qf <- if (!is.null(r$slQ_fail)) r$slQ_fail else NA_integer_
  gf <- if (!is.null(r$slG_fail)) r$slG_fail else NA_integer_
  ck <- if (!is.null(r$coarsen_K)) r$coarsen_K
        else if (!is.null(r$cell$coarsen_K)) r$cell$coarsen_K else Inf
  if (is.null(byid[[id]])) byid[[id]] <- list(cell = r$cell, est = r$est, se = r$se,
                                ess = r$ess, truth = r$truth, estimators = r$estimators,
                                n_attempt = na, slQ_fail = qf, slG_fail = gf, coarsen_K = ck)
  else { byid[[id]]$est <- rbind(byid[[id]]$est, r$est)
         byid[[id]]$se  <- rbind(byid[[id]]$se,  r$se)
         byid[[id]]$ess <- c(byid[[id]]$ess, r$ess)
         byid[[id]]$n_attempt <- byid[[id]]$n_attempt + na
         byid[[id]]$slQ_fail  <- sum(byid[[id]]$slQ_fail, qf, na.rm = TRUE)
         byid[[id]]$slG_fail  <- sum(byid[[id]]$slG_fail, gf, na.rm = TRUE) }
}

rows <- list()
for (id in names(byid)) {
  b <- byid[[id]]; truth <- b$truth; natt <- b$n_attempt
  for (k in seq_along(b$estimators)) {
    e <- b$est[, k]; s <- b$se[, k]; ok <- is.finite(e)
    cov <- if (all(is.na(s))) NA_real_ else mean(abs(e[ok] - truth) <= 1.96 * s[ok], na.rm = TRUE)
    rows[[length(rows) + 1]] <- data.frame(
      cell_id = id, mech = b$cell$mech, delta = b$cell$delta, outcome = b$cell$outcome,
      eta = b$cell$eta, coarsen_K = b$coarsen_K, estimator = b$estimators[k], reps = sum(ok), n_attempt = natt,
      na_rate = 1 - sum(ok) / natt, truth = truth, ess = mean(b$ess, na.rm = TRUE),
      slQ_fail_rate = b$slQ_fail / natt, slG_fail_rate = b$slG_fail / natt,
      bias = mean(e[ok]) - truth, mcse_bias = sd(e[ok]) / sqrt(sum(ok)),
      emp_sd = sd(e[ok]), mcse_empsd = sd(e[ok]) / sqrt(2 * (sum(ok) - 1)),
      rmse = sqrt(mean((e[ok] - truth)^2)),
      coverage = cov, mcse_cov = if (is.na(cov)) NA else sqrt(cov * (1 - cov) / sum(ok)),
      stringsAsFactors = FALSE)
  }
}
res <- do.call(rbind, rows)
res <- res[order(res$cell_id, match(res$estimator, EST_ORDER)), ]
write.csv(res, file.path(RESULTS, "regmode_summary.csv"), row.names = FALSE)
cat("wrote", file.path(RESULTS, "regmode_summary.csv"), "with", nrow(res), "rows\n")

present <- intersect(EST_ORDER, unique(res$estimator))
pick <- function(mech, delta, outcome, col, ests = present) {
  sapply(ests, function(es) {
    v <- res[[col]][res$mech == mech & (is.na(res$delta) | res$delta == delta) &
                    res$outcome == outcome & res$estimator == es & res$eta == 1 &
                    is.infinite(res$coarsen_K)]
    if (length(v)) v[1] else NA
  })
}
finite_mat <- function(m) any(is.finite(m))
okabe <- c("#0072B2", "#D55E00")
pdf(file.path(RESULTS, "fig_sim_arc.pdf"), width = 12.5, height = 4.4, pointsize = 11)
par(mfrow = c(1, 3), mar = c(7.2, 4.3, 2.6, 0.8), mgp = c(2.6, 0.8, 0), las = 2)

covM <- rbind(ST = pick("ST", NA, "correct", "coverage"), GT = pick("GT", 0.05, "correct", "coverage"))
if (finite_mat(covM)) {
  barplot(covM, beside = TRUE, col = okabe, ylim = c(0, 1.26), yaxt = "n", ylab = "95% CI coverage")
  axis(2, at = seq(0, 1, 0.2))
  abline(h = 0.95, lty = 2, col = "grey40"); box()
  par(las = 1); mtext("(a) Regularity: coverage, ST vs GT", side = 3, line = 0.5, font = 1); par(las = 2)
  legend("topright", bty = "n", cex = 0.85, fill = okabe,
         legend = c("Sample-treatment", "Generate-treatment (delta=.05)"))
} else { plot.new(); mtext("(a) coverage: cells absent", 3) }

rmseM <- rbind(correct = pick("GT", 0.05, "correct", "rmse"), wrong = pick("GT", 0.05, "wrong", "rmse"))
if (finite_mat(rmseM)) {
  barplot(rmseM, beside = TRUE, col = okabe, density = c(-1, 30), angle = c(0, 45),
          ylim = c(0, max(rmseM, na.rm = TRUE) * 1.12), ylab = "RMSE (marginal risk difference)"); box()
  par(las = 1); mtext("(b) Projection: RMSE, correct vs wrong", side = 3, line = 0.5, font = 1); par(las = 2)
  legend("topright", bty = "n", cex = 0.85, fill = okabe, density = c(-1, 30), angle = c(0, 45),
         legend = c("Outcome model correct", "Outcome model wrong"))
} else { plot.new(); mtext("(b) rmse: cells absent", 3) }

gmin <- c(0.10, 0.025, 0.01)
gbBias <- function(mech, delta) abs(c(
  pick(mech, delta, "correct", "bias")["TMLE-gb.10"],
  pick(mech, delta, "correct", "bias")["TMLE"],
  pick(mech, delta, "correct", "bias")["TMLE-gb.01"]))
bST <- gbBias("ST", NA); bGT <- gbBias("GT", 0.05)
if (any(is.finite(c(bST, bGT)))) {
  ymax <- max(0.01, max(c(bST, bGT), na.rm = TRUE)) * 1.15
  plot(gmin, bST, log = "x", type = "b", pch = 19, lwd = 2, col = okabe[2], ylim = c(0, ymax),
       xlab = expression(paste("Propensity floor  ", g[min], "  (log)")),
       ylab = "|bias| of super-learner TMLE"); box()
  lines(gmin, bGT, type = "b", pch = 1, lty = 2, lwd = 2, col = okabe[1])
  par(las = 1); mtext("(c) Boundary: TMLE bias vs positivity floor", side = 3, line = 0.5, font = 1); par(las = 2)
  legend("topright", bty = "n", cex = 0.85, col = okabe[c(2,1)], lty = c(1,2), pch = c(19,1), lwd = 2,
         legend = c("Sample-treatment", "Generate-treatment (delta=.05)"))
} else { plot.new(); mtext("(c) gbound sweep: cells absent", 3) }
dev.off()
cat("wrote", file.path(RESULTS, "fig_sim_arc.pdf"), "\n")
