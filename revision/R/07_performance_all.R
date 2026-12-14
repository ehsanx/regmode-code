#!/usr/bin/env Rscript
# Performance of every estimator in every cell, with Monte Carlo standard errors and
# denominators, from the shipped replicate-level records. Feeds the appendix grids and the
# clipping and support displays.
#
#   Rscript revision/R/07_performance_all.R [--in revision/inputs] [--out revision/generated]
#
# Outputs: performance_all.csv, failures.csv, failures_by_experiment.csv, table_cells_supp.tex,
#          table_grid_supp.tex, table_failures_supp.tex

source(file.path(Sys.getenv("REVISION_DIR", "revision"), "R", "00_common.R"))
opt <- parse_args(list(`in` = file.path(revision_dir(), "inputs"), out = file.path(revision_dir(), "generated")))
ensure_dir(opt$out)
cells <- read.csv(file.path(opt$`in`, "cells.csv"), stringsAsFactors = FALSE)
recs <- list(main = read_csv_gz(file.path(opt$`in`, "records_main.csv.gz")),
             crossfit = read_csv_gz(file.path(opt$`in`, "records_crossfit.csv.gz")))

rows <- list()
for (i in seq_len(nrow(cells))) {
  cl <- cells[i, ]; r <- recs[[cl$experiment]]; r <- r[r$cell_id == cl$cell_id, ]
  keys <- sub("^est_", "", grep("^est_", names(r), value = TRUE))
  for (k in keys) {
    p <- perf(r[[paste0("est_", k)]], r[[paste0("se_", k)]], cl$truth)
    rows[[length(rows) + 1L]] <- cbind(
      data.frame(experiment = cl$experiment, cell_id = cl$cell_id, mech = cl$mech, delta = cl$delta,
                 outcome = cl$outcome, eta = cl$eta, coarsen_K = cl$coarsen_K, truth = cl$truth,
                 key = k, estimator = unname(EST_PAPER[k]), stringsAsFactors = FALSE),
      as.data.frame(p))
  }
}
perf_all <- do.call(rbind, rows)
write_csv_plain(perf_all, file.path(opt$out, "performance_all.csv"))

# ---- reader-facing cell descriptions ----------------------------------------------------------
design_label <- function(mech, delta) ifelse(mech == "ST", "Recorded", sprintf("Generated, %s", formatC(delta, format = "f", digits = 2)))
outcome_label <- function(o) ifelse(o == "correct", "Additive", "Nonlinear")
k_label <- function(K) ifelse(is.na(K) | is.infinite(K), "Full", as.character(K))
ord <- order(match(cells$experiment, c("main", "crossfit")), cells$cell_id)
cl <- cells[ord, ]
n_all <- vapply(seq_len(nrow(cl)), function(i) {
  r <- recs[[cl$experiment[i]]]; r <- r[r$cell_id == cl$cell_id[i], ]
  e <- as.matrix(r[grep("^est_", names(r))]); sum(rowSums(!is.finite(e)) == 0)
}, 0)
tab <- c("\\begin{tabular}{@{}llllrrrrr@{}}", "\\toprule",
         "Cell & Treatment & Outcome & Strata & $\\eta$ & $\\psi^{*}$ & Chunks & Datasets & Complete \\\\", "\\midrule")
for (i in seq_len(nrow(cl))) {
  if (i > 1 && cl$experiment[i] != cl$experiment[i - 1]) tab <- c(tab, "\\midrule")
  tab <- c(tab, sprintf("\\hyperref[cell:%s]{\\texttt{%s}} & %s & %s & %s & %s & %s & %d & %s & %s \\\\",
                        cl$cell_id[i],
                        gsub("_", "\\_", cl$cell_id[i], fixed = TRUE), design_label(cl$mech[i], cl$delta[i]),
                        outcome_label(cl$outcome[i]), k_label(cl$coarsen_K[i]), formatC(cl$eta[i], format = "f", digits = 1),
                        num(cl$truth[i], 5), cl$n_chunks[i], format(cl$n_attempt[i], big.mark = ","), format(n_all[i], big.mark = ",")))
}
tab <- c(tab, "\\bottomrule", "\\end{tabular}")
write_lines(tab, file.path(opt$out, "table_cells_supp.tex"))

# ---- full grid (longtable): one block per cell --------------------------------------------------
pp <- function(x, d = 2) tex_minus(formatC(100 * x, format = "f", digits = d))
lt <- c("\\begin{longtable}{@{}lrrrrrrrr@{}}",
        "\\caption{Performance of every estimator in every cell. Bias, empirical standard deviation (SD) and root mean squared error (RMSE) are in percentage points, with Monte Carlo standard errors in parentheses. $n$ is the number of simulated datasets with a finite point estimate. Coverage uses datasets that also have a finite standard error ($n_{\\mathrm{CI}}$). SE/SD is the root mean square of the reported standard errors divided by the empirical SD. Lo/Hi count intervals lying entirely below or above $\\psi^{*}$.}\\label{tab:grid}\\\\",
        "\\toprule", "Estimator & $n$ & Bias & SD & RMSE & SE/SD & $n_{\\mathrm{CI}}$ & Coverage, \\% & Lo/Hi \\\\", "\\midrule", "\\endfirsthead",
        "\\toprule", "Estimator & $n$ & Bias & SD & RMSE & SE/SD & $n_{\\mathrm{CI}}$ & Coverage, \\% & Lo/Hi \\\\", "\\midrule", "\\endhead",
        "\\midrule \\multicolumn{9}{r}{\\emph{continued}} \\\\", "\\endfoot", "\\bottomrule", "\\endlastfoot")
key_order <- names(EST_PAPER)
for (i in seq_len(nrow(cl))) {
  p <- perf_all[perf_all$cell_id == cl$cell_id[i], ]; p <- p[order(match(p$key, key_order)), ]
  res <- if (is.na(cl$coarsen_K[i]) || is.infinite(cl$coarsen_K[i])) "full resolution" else sprintf("%s propensity strata", k_label(cl$coarsen_K[i]))
  head <- sprintf("\\multicolumn{9}{@{}l}{\\phantomsection\\label{cell:%s}\\textbf{\\texttt{%s}}\\quad %s treatment, %s outcome, %s%s, $\\psi^{*} = %s$, %s datasets} \\\\",
                  cl$cell_id[i],
                  gsub("_", "\\_", cl$cell_id[i], fixed = TRUE), tolower(design_label(cl$mech[i], cl$delta[i])),
                  tolower(outcome_label(cl$outcome[i])), res,
                  if (cl$eta[i] != 1) sprintf(", $\\eta = %s$", formatC(cl$eta[i], format = "f", digits = 1)) else "",
                  num(cl$truth[i], 5), format(cl$n_attempt[i], big.mark = ","))
  head <- sub("generated, ([0-9.]+) treatment", "generated treatment (floor \\1)", head)
  lt <- c(lt, if (i > 1) "\\addlinespace[4pt]", "\\nopagebreak", head, "\\nopagebreak")
  for (j in seq_len(nrow(p))) {
    q <- p[j, ]; has_ci <- is.finite(q$coverage)
    lt <- c(lt, sprintf("\\quad %s & %d & %s (%s) & %s & %s (%s) & %s & %s & %s & %s \\\\",
                        q$estimator, q$n_est, pp(q$bias), formatC(100 * q$mcse_bias, format = "f", digits = 2), pp(q$emp_sd),
                        pp(q$rmse), formatC(100 * q$mcse_rmse, format = "f", digits = 2),
                        if (has_ci) num(q$se_ratio, 2) else "--", if (has_ci) as.character(q$n_cov) else "--",
                        if (has_ci) sprintf("%s (%s)", pct(q$coverage), pct(q$mcse_cov)) else "--",
                        if (has_ci) sprintf("%d/%d", q$miss_below, q$miss_above) else "--"))
    if (j < nrow(p)) lt <- c(lt, "\\nopagebreak")
  }
}
lt <- c(lt, "\\end{longtable}")
write_lines(lt, file.path(opt$out, "table_grid_supp.tex"))

# ---- failures: estimator rows with fewer usable datasets than attempts ----------------------------
f <- perf_all[perf_all$n_est < perf_all$n_attempt | (is.finite(perf_all$coverage) & perf_all$n_cov < perf_all$n_est), ]
f <- f[order(match(f$experiment, c("main", "crossfit")), f$cell_id, match(f$key, key_order)), ]
# One row per cell: within a cell every affected estimator is missing on the same datasets (asserted
# below from the records), so the per-estimator rows collapse without loss.
stopifnot(all(f$n_est == f$n_cov))
ft <- c("\\begin{tabular}{@{}lrrl@{}}", "\\toprule",
        "Cell & Datasets & Without estimate & Estimators affected \\\\", "\\midrule")
fail_datasets <- c(main = 0L, crossfit = 0L)
for (id in unique(f$cell_id)) {
  fc <- f[f$cell_id == id, ]; ex <- fc$experiment[1]
  r <- recs[[ex]]; r <- r[r$cell_id == id, ]
  miss <- sapply(fc$key, function(k) !is.finite(r[[paste0("est_", k)]]))
  stopifnot(all(miss == miss[, 1]), length(unique(fc$n_attempt - fc$n_est)) == 1L)
  fail_datasets[[ex]] <- fail_datasets[[ex]] + sum(miss[, 1])
  ft <- c(ft, sprintf("\\texttt{%s} & %s & %d & %s \\\\", gsub("_", "\\_", id, fixed = TRUE),
                      format(fc$n_attempt[1], big.mark = ","), fc$n_attempt[1] - fc$n_est[1], paste(fc$estimator, collapse = "; ")))
}
ft <- c(ft, "\\bottomrule", "\\end{tabular}")
write_lines(ft, file.path(opt$out, "table_failures_supp.tex"))
write_csv_plain(data.frame(experiment = names(fail_datasets), datasets_with_missing_logistic_estimates = unname(fail_datasets),
                           datasets_attempted = c(sum(cells$n_attempt[cells$experiment == "main"]), sum(cells$n_attempt[cells$experiment == "crossfit"]))),
                file.path(opt$out, "failures_by_experiment.csv"))
write_csv_plain(f[c("experiment", "cell_id", "key", "n_attempt", "n_est", "n_cov")], file.path(opt$out, "failures.csv"))

cat("cells:", nrow(cells), " estimator rows:", nrow(perf_all), " rows with missing results:", nrow(f), "\n")
print(f[c("cell_id", "key", "n_attempt", "n_est", "n_cov")], row.names = FALSE)
g <- perf_all[grepl("^k0|^c01$|^c05$", perf_all$cell_id) & perf_all$key %in% c("tmle_sl", "aipw_sl", "tmle_glm", "gcomp", "ipw"),
              c("cell_id", "key", "n_est", "bias", "emp_sd", "rmse", "se_ratio", "coverage")]
print(format(g, digits = 3), row.names = FALSE)
cat("wrote performance grid to", opt$out, "\n")
