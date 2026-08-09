RES <- Sys.getenv("REGMODE_RESULTS", "output/results")
res <- read.csv(file.path(RES, "regmode_summary.csv"), stringsAsFactors = FALSE)
oc  <- read.csv(file.path(RES, "oracle_diagnostic.csv"), stringsAsFactors = FALSE)
NFULL <- 5735
okabe <- c("#0072B2", "#D55E00")

covof <- function(cid, est = "TMLE") {
  v <- res$coverage[res$cell_id == cid & res$estimator == est]; if (length(v)) v[1] else NA
}
Kc  <- c(6, 11, 23, 45)
st  <- c(vapply(Kc, function(K) covof(sprintf("k%03d_ST", K)), 0), covof("c01"))
gt  <- c(vapply(Kc, function(K) covof(sprintf("k%03d_GT", K)), 0), covof("c05"))
Kx  <- c(Kc, NFULL)

pdf(file.path(RES, "fig_granularity.pdf"), width = 9.6, height = 4.3, pointsize = 11)
par(mfrow = c(1, 2), mar = c(4.4, 4.3, 2.6, 4.3), mgp = c(2.5, 0.8, 0))

plot(oc$K, oc$overlap_floor, log = "x", type = "b", pch = 19, lwd = 2, col = okabe[2],
     ylim = c(0, 0.5), xlab = "Covariate resolution: PS strata K (log)", ylab = "Oracle overlap floor")
abline(h = 0.05, col = okabe[1], lty = 2, lwd = 2); abline(h = 0, col = "grey55", lty = 3)
par(new = TRUE)
plot(oc$K, oc$single_trt_mass, log = "x", type = "l", lty = 3, lwd = 2, col = "grey30",
     axes = FALSE, xlab = "", ylab = "", ylim = c(0, 1))
axis(4); mtext("Single-treatment mass", side = 4, line = 2.6)
legend("left", bty = "n", col = c(okabe[2], okabe[1], "grey30"), lty = c(1, 2, 3), pch = c(19, NA, NA),
       lwd = 2, legend = c("Oracle overlap floor", "Declared GT floor 0.05", "Single-treatment mass"))
mtext("(a) The law: regularity is granularity-indexed", side = 3, line = 0.6)

plot(Kx, st, log = "x", type = "b", pch = 19, lwd = 2, col = okabe[2], ylim = c(0, 1),
     xlab = "Covariate resolution: PS strata K (log)", ylab = "95% CI coverage, super-learner TMLE")
lines(Kx, gt, type = "b", pch = 1, lty = 2, lwd = 2, col = okabe[1])
abline(h = 0.95, col = "grey40", lty = 3)
axis(1, at = NFULL, labels = "full")
legend("bottomleft", bty = "n", col = okabe[c(2, 1)], lty = c(1, 2), pch = c(19, 1), lwd = 2,
       legend = c("Sample-treatment", "Generate-treatment (control)"))
mtext("(b) The estimator: coverage recovers as overlap returns", side = 3, line = 0.6)
dev.off()
cat("wrote", file.path(RES, "fig_granularity.pdf"), "\n")
cat("ST TMLE coverage by K:", paste(sprintf("K=%s:%.2f", c(Kc, "full"), st), collapse = "  "), "\n")
