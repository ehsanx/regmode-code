DATA    <- Sys.getenv("REGMODE_DATA",    "data/rhc.rds")
RESULTS <- Sys.getenv("REGMODE_RESULTS", "output/results")
DELTA   <- as.numeric(Sys.getenv("REGMODE_DELTA", "0.05"))
dir.create(RESULTS, showWarnings = FALSE, recursive = TRUE)

obj <- readRDS(DATA); rhc <- obj$data; vars <- obj$vars
A <- as.numeric(rhc$swang1); n <- nrow(rhc)

Zfull <- model.matrix(reformulate(vars), data = rhc)[, -1, drop = FALSE]
dup   <- duplicated(Zfull) | duplicated(Zfull, fromLast = TRUE)
frac_unique <- mean(!dup)

ps <- fitted(glm(reformulate(vars, response = "swang1"), data = rhc, family = binomial))
ps_min <- min(pmin(ps, 1 - ps))
Kgrid <- unique(round(exp(seq(log(2), log(n), length.out = 24))))
tab <- data.frame()
for (K in Kgrid) {
  br <- quantile(ps, seq(0, 1, length.out = K + 1)); br[1] <- -Inf; br[K + 1] <- Inf
  b  <- cut(ps, br, labels = FALSE)
  gk <- tapply(A, b, mean); ck <- tapply(A, b, length)
  occ <- !is.na(ck) & ck > 0
  tab <- rbind(tab, data.frame(
    K = K,
    n_occupied      = sum(occ),
    overlap_floor   = min(pmin(gk[occ], 1 - gk[occ])),
    single_trt_mass = sum(ck[occ][gk[occ] == 0 | gk[occ] == 1]) / n,
    degenerate_strata_frac = mean(gk[occ] == 0 | gk[occ] == 1)))
}

write.csv(tab, file.path(RESULTS, "oracle_diagnostic.csv"), row.names = FALSE)

coarse <- tab$K[max(which(tab$overlap_floor >= DELTA))]
fine   <- tail(tab$K, 1)
mid    <- tab$K[which.min(abs(tab$overlap_floor - DELTA / 2))]
cat(sprintf("RHC n=%d  exposure prev=%.3f  fitted-PS floor=%.3f  frac non-duplicated rows=%.3f\n",
            n, mean(A), ps_min, frac_unique))
cat("oracle overlap floor vs granularity (K PS-strata):\n")
print(within(tab, { overlap_floor <- round(overlap_floor,3)
                    single_trt_mass <- round(single_trt_mass,3)
                    degenerate_strata_frac <- round(degenerate_strata_frac,3) }), row.names = FALSE)
cat(sprintf("\nPRE-SELECTED coarse-covariate ST levels (delta=%.2f): coarse K=%d (floor>=delta), mid K=%d, fine K=%d (floor~0)\n",
            DELTA, coarse, mid, fine))
cat(sprintf("=> at fine resolution the oracle floor is %.3f with %.1f%% single-treatment mass:\n",
            tail(tab$overlap_floor,1), 100*tail(tab$single_trt_mass,1)))
cat("   the ST law is degenerate BY CONSTRUCTION, with no estimator involved.\n")

pdf(file.path(RESULTS, "fig_oracle.pdf"), width = 6.6, height = 4.4, pointsize = 11)
par(mar = c(4.3, 4.3, 2.6, 4.3), mgp = c(2.5, 0.8, 0))
plot(tab$K, tab$overlap_floor, log = "x", type = "b", pch = 19, lwd = 2, col = "#D55E00",
     ylim = c(0, 0.5), xlab = "Covariate resolution: number of PS strata K (log)",
     ylab = "Oracle overlap floor")
abline(h = DELTA, col = "#0072B2", lty = 2, lwd = 2); abline(h = 0, col = "grey50", lty = 3)
par(new = TRUE)
plot(tab$K, tab$single_trt_mass, log = "x", type = "b", pch = 1, lty = 3, col = "grey30",
     axes = FALSE, xlab = "", ylab = "", ylim = c(0, 1))
axis(4); mtext("Single-treatment mass", side = 4, line = 2.6)
legend("right", bty = "n", col = c("#D55E00", "#0072B2", "grey30"), lty = c(1, 2, 3),
       pch = c(19, NA, 1), lwd = 2, legend = c("Oracle overlap floor (ST)",
       sprintf("Declared GT floor delta=%.2f", DELTA), "Single-treatment mass"))
mtext("Regularity is granularity-indexed (law-level, no estimator)", side = 3, line = 0.6)
dev.off()
cat("wrote", file.path(RESULTS, "oracle_diagnostic.csv"), "and fig_oracle.pdf\n")
