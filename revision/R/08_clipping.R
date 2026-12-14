#!/usr/bin/env Rscript
# Propensity-floor ("clipping") display: deterministic design calculations joined with the saved
# Monte Carlo results of the generated-treatment cells.
#
#   Rscript revision/R/08_clipping.R [--in revision/inputs] [--out revision/generated]
#
# Needs performance_all.csv in --out (script 07) and design/*.csv in --in (outputs of scripts 05 and
# 05b, shipped).
# Outputs: clipping_table.csv, limits_vs_saved.csv, tmle_bounds.csv, ipw_check_comparison.csv,
#          table_clipping.tex (main text), fig_clipping.pdf, and for the appendix
#          table_clipping_supp.tex, table_limits_supp.tex, table_ipwrow_supp.tex,
#          table_floorsweep_supp.tex, table_gbound_supp.tex, table_package_supp.tex,
#          table_ipwcheck_supp.tex

source(file.path(Sys.getenv("REVISION_DIR", "revision"), "R", "00_common.R"))
opt <- parse_args(list(`in` = file.path(revision_dir(), "inputs"), out = file.path(revision_dir(), "generated")))
ensure_dir(opt$out)
rd <- function(f) read.csv(f, stringsAsFactors = FALSE)
clipd <- rd(file.path(opt$`in`, "design", "design_clipping.csv"))
lims  <- rd(file.path(opt$`in`, "design", "design_limits.csv"))
hist  <- rd(file.path(opt$`in`, "design", "design_propensity_hist.csv"))
perf  <- rd(file.path(opt$out, "performance_all.csv"))
cells <- rd(file.path(opt$`in`, "cells.csv"))
n_cohort <- rd(file.path(opt$`in`, "design", "design_cohort.csv")); n_cohort <- n_cohort$value[n_cohort$quantity == "n"]

# ---- join: one row per outcome x floor -------------------------------------------------------------
main_cells <- cells[cells$experiment == "main" & cells$mech == "GT" & cells$eta == 1 &
                      (is.na(cells$coarsen_K) | is.infinite(cells$coarsen_K)), ]
get <- function(cell, key, field) {
  if (is.na(cell)) return(NA_real_)
  v <- perf[[field]][which(perf$cell_id == cell & perf$key == key)]
  if (length(v) == 1L) as.numeric(v) else NA_real_
}
tab <- clipd
tab$cell_id <- vapply(seq_len(nrow(tab)), function(i) {
  m <- main_cells$cell_id[main_cells$outcome == tab$outcome[i] & abs(main_cells$delta - tab$floor[i]) < 1e-9]
  if (length(m)) m else NA_character_
}, "")
for (k in c("ipw", "gcomp", "aipw", "unadj", "tmle_glm", "aipw_sl", "tmle_sl")) {
  tab[[paste0("saved_bias_", k)]]      <- vapply(tab$cell_id, get, 0, key = k, field = "bias")
  tab[[paste0("saved_mcse_bias_", k)]] <- vapply(tab$cell_id, get, 0, key = k, field = "mcse_bias")
  tab[[paste0("saved_emp_sd_", k)]]    <- vapply(tab$cell_id, get, 0, key = k, field = "emp_sd")
  tab[[paste0("saved_cov_", k)]]       <- vapply(tab$cell_id, get, 0, key = k, field = "coverage")
  tab[[paste0("saved_n_", k)]]         <- vapply(tab$cell_id, get, 0, key = k, field = "n_est")
}
tab$z_ipw <- (tab$saved_bias_ipw - tab$limit_bias_ipw) / tab$saved_mcse_bias_ipw
write_csv_plain(tab, file.path(opt$out, "clipping_table.csv"))

pp3 <- function(x) ifelse(is.na(x), "--", tex_minus(snum(100 * x, 3)))
floor_lab <- function(d) ifelse(d == 0, "None", formatC(d, format = "f", digits = 2))
A <- tab[tab$outcome == "correct", ]; N <- tab[tab$outcome == "wrong", ]
stopifnot(identical(A$floor, N$floor))

# ---- main-text table ---------------------------------------------------------------------------------
t1 <- c("\\begin{tabular}{@{}lrrrrrrrr@{}}", "\\toprule",
        " & & & & \\multicolumn{2}{c}{Additive outcome} & \\multicolumn{2}{c}{Nonlinear outcome} & \\\\",
        "\\cmidrule(lr){5-6}\\cmidrule(lr){7-8}",
        "Floor $\\delta$ & Moved, \\% & TV & $V_{\\delta}$ & Limit & Simulated & Limit & Simulated & TMLE cov., \\% \\\\", "\\midrule")
for (i in seq_len(nrow(A))) {
  sim <- function(r) if (is.na(r$saved_bias_ipw)) "--" else sprintf("%s (%s)", pp3(r$saved_bias_ipw), formatC(100 * r$saved_mcse_bias_ipw, format = "f", digits = 3))
  t1 <- c(t1, sprintf("%s & %s & %s & %s & %s & %s & %s & %s & %s \\\\", floor_lab(A$floor[i]),
                      formatC(100 * A$rows_touched[i], format = "f", digits = 2), formatC(A$tv_from_unclipped[i], format = "f", digits = 5),
                      num(A$efficiency_bound_V[i], 3), pp3(A$limit_bias_ipw[i]), sim(A[i, ]), pp3(N$limit_bias_ipw[i]), sim(N[i, ]),
                      if (is.na(A$saved_cov_tmle_sl[i])) "--" else pct(A$saved_cov_tmle_sl[i])))
}
t1 <- c(t1, "\\bottomrule", "\\end{tabular}")
write_lines(t1, file.path(opt$out, "table_clipping.tex"))

# ---- appendix: full floor sweep ------------------------------------------------------------------------
t2 <- c("\\begin{tabular}{@{}lrrrrrrrrr@{}}", "\\toprule",
        "Floor $\\delta$ & Below, \\% & Above, \\% & TV & Max shift & Treated, \\% & $V_{\\delta}$ & $\\sqrt{V_{\\delta}/n}$, pp & ESS/$n$ & PS error \\\\", "\\midrule")
for (i in seq_len(nrow(A)))
  t2 <- c(t2, sprintf("%s & %s & %s & %s & %s & %s & %s & %s & %s & %s \\\\", floor_lab(A$floor[i]),
                      formatC(100 * A$rows_below_floor[i], format = "f", digits = 2), formatC(100 * A$rows_above_ceiling[i], format = "f", digits = 2),
                      formatC(A$tv_from_unclipped[i], format = "f", digits = 5), num(A$max_abs_shift[i], 3),
                      formatC(100 * A$treated_fraction[i], format = "f", digits = 2), num(A$efficiency_bound_V[i], 3),
                      formatC(100 * A$reference_se[i], format = "f", digits = 3), num(A$expected_ess_fraction[i], 3),
                      num(A$working_ps_mean_abs_error[i], 4)))
t2 <- c(t2, "\\midrule", "\\multicolumn{10}{@{}l}{\\emph{Nonlinear outcome (covariate and treatment quantities as above)}} \\\\")
for (i in seq_len(nrow(N)))
  t2 <- c(t2, sprintf("%s & & & & & & %s & %s & & \\\\", floor_lab(N$floor[i]), num(N$efficiency_bound_V[i], 3),
                      formatC(100 * N$reference_se[i], format = "f", digits = 3)))
t2 <- c(t2, "\\bottomrule", "\\end{tabular}")
write_lines(t2, file.path(opt$out, "table_clipping_supp.tex"))

# ---- appendix: limiting bias of the logistic-nuisance estimators vs the saved Monte Carlo bias ------------
lim <- merge(lims, cells[c("cell_id", "truth")], by = "cell_id")
lim$saved_bias <- mapply(function(c, k) get(c, k, "bias"), lim$cell_id, lim$key)
lim$saved_mcse <- mapply(function(c, k) get(c, k, "mcse_bias"), lim$cell_id, lim$key)
lim$saved_cov  <- mapply(function(c, k) get(c, k, "coverage"), lim$cell_id, lim$key)
lim$z <- (lim$saved_bias - lim$limit_bias) / lim$saved_mcse
write_csv_plain(lim, file.path(opt$out, "limits_vs_saved.csv"))
keys <- c("unadj", "gcomp", "ipw", "aipw"); ids <- unique(lim$cell_id[order(lim$cell_id)])
t3 <- c("\\begin{tabular}{@{}l" , "", "\\toprule")
t3[1] <- "\\begin{tabular}{@{}lrrrrrrrr@{}}"
t3[2] <- "\\toprule"
t3 <- c(t3[1:2], " & \\multicolumn{2}{c}{Unadjusted} & \\multicolumn{2}{c}{g-computation} & \\multicolumn{2}{c}{IPW, logistic} & \\multicolumn{2}{c}{AIPW, logistic} \\\\",
        "\\cmidrule(lr){2-3}\\cmidrule(lr){4-5}\\cmidrule(lr){6-7}\\cmidrule(lr){8-9}",
        "Cell & Limit & Sim. & Limit & Sim. & Limit & Sim. & Limit & Sim. \\\\", "\\midrule")
for (id in ids) {
  cellsk <- vapply(keys, function(k) {
    r <- lim[lim$cell_id == id & lim$key == k, ]
    sprintf("%s & %s", tex_minus(snum(100 * r$limit_bias, 2)), tex_minus(snum(100 * r$saved_bias, 2)))
  }, "")
  t3 <- c(t3, sprintf("\\texttt{%s} & %s \\\\", id, paste(cellsk, collapse = " & ")))
}
t3 <- c(t3, "\\bottomrule", "\\end{tabular}")
t3 <- gsub("+0.00", "0.00", t3, fixed = TRUE); t3 <- gsub("$-$0.00", "0.00", t3, fixed = TRUE)
write_lines(t3, file.path(opt$out, "table_limits_supp.tex"))

# ---- appendix: the pieces of the IPW limit at every floor ---------------------------------------------------
dash <- function(x, f) ifelse(is.na(x), "--", f(x))
t4 <- c("\\begin{tabular}{@{}lrrrrrrrrrrrr@{}}", "\\toprule",
        " & \\multicolumn{2}{c}{Patients} & \\multicolumn{2}{c}{Mean below floor} & \\multicolumn{2}{c}{Ratio $r_1$} & \\multicolumn{3}{c}{Additive outcome (pp)} & \\multicolumn{3}{c}{Nonlinear outcome (pp)} \\\\",
        "\\cmidrule(lr){2-3}\\cmidrule(lr){4-5}\\cmidrule(lr){6-7}\\cmidrule(lr){8-10}\\cmidrule(l){11-13}",
        "Floor $\\delta$ & below & above & $\\hat g$ & $h_\\delta$ & mean below & max & Treated & Untreated & Limit & Treated & Untreated & Limit \\\\",
        "\\midrule")
for (i in seq_len(nrow(A)))
  t4 <- c(t4, sprintf("%s & %s & %s & %s & %s & %s & %s & %s & %s & %s & %s & %s & %s \\\\", floor_lab(A$floor[i]),
                      formatC(A$n_below_floor[i], format = "d", big.mark = "{,}"), formatC(A$n_above_ceiling[i], format = "d", big.mark = "{,}"),
                      dash(A$fitted_ps_mean_below_floor[i], function(x) num(x, 4)), dash(A$working_ps_mean_below_floor[i], function(x) num(x, 4)),
                      dash(A$ratio1_mean_below_floor[i], function(x) num(x, 2)), num(A$ratio1_max[i], 2),
                      pp3(A$ipw_arm1_error[i]), pp3(A$ipw_arm0_error[i]), pp3(A$limit_bias_ipw[i]),
                      pp3(N$ipw_arm1_error[i]), pp3(N$ipw_arm0_error[i]), pp3(N$limit_bias_ipw[i])))
t4 <- c(t4, "\\bottomrule", "\\end{tabular}")
t4 <- gsub("+0.000", "0.000", t4, fixed = TRUE); t4 <- gsub("$-$0.000", "0.000", t4, fixed = TRUE)
write_lines(t4, file.path(opt$out, "table_ipwrow_supp.tex"))
stopifnot(max(abs(tab$ipw_arm1_error - tab$ipw_arm0_error - tab$limit_bias_ipw)) < 1e-12)

# ---- appendix: every interval estimator at every floor (RMSE in pp / coverage in %) ---------------------------
sweep_keys <- c("unadj", "gcomp", "ipw", "aipw", "tmle_glm", "aipw_sl", "tmle_sl")
t5 <- c("\\begin{tabular}{@{}llccccccc@{}}", "\\toprule",
        "Outcome & Floor & Unadjusted & g-comp. & IPW & AIPW & TMLE & AIPW & TMLE \\\\",
        " & $\\delta$ & & & logistic & logistic & logistic & super learner & super learner \\\\", "\\midrule")
for (oc in c("correct", "wrong")) {
  S <- tab[tab$outcome == oc & !is.na(tab$cell_id), ]
  for (i in seq_len(nrow(S))) {
    cellsk <- vapply(sweep_keys, function(k) sprintf("%s / %s", formatC(100 * get(S$cell_id[i], k, "rmse"), format = "f", digits = 2),
                                                     pct(get(S$cell_id[i], k, "coverage"))), "")
    t5 <- c(t5, sprintf("%s & %s (\\texttt{%s}) & %s \\\\", if (i == 1L) c(correct = "Additive", wrong = "Nonlinear")[[oc]] else "",
                        floor_lab(S$floor[i]), S$cell_id[i], paste(cellsk, collapse = " & ")))
  }
  if (oc == "correct") t5 <- c(t5, "\\addlinespace")
}
t5 <- c(t5, "\\bottomrule", "\\end{tabular}")
write_lines(t5, file.path(opt$out, "table_floorsweep_supp.tex"))

# ---- appendix: the bound that TMLE applies to its estimated propensity (analyst-side truncation) -------------
gb_keys <- c(tmle_sl_gb01 = "0.01", tmle_sl = "0.025", tmle_sl_gb10 = "0.10")
gb_cells <- cells[cells$experiment == "main" & cells$eta == 1 & (is.na(cells$coarsen_K) | is.infinite(cells$coarsen_K)), ]
gb_cells <- gb_cells[order(gb_cells$outcome, gb_cells$mech != "ST", gb_cells$delta), ]
t6 <- c("\\begin{tabular}{@{}llrrrrrrrrr@{}}", "\\toprule",
        " & & \\multicolumn{3}{c}{Bound 0.01} & \\multicolumn{3}{c}{Bound 0.025 (study)} & \\multicolumn{3}{c}{Bound 0.10} \\\\",
        "\\cmidrule(lr){3-5}\\cmidrule(lr){6-8}\\cmidrule(l){9-11}",
        "Outcome & Design & Bias & SE/SD & Cov. & Bias & SE/SD & Cov. & Bias & SE/SD & Cov. \\\\", "\\midrule")
gb_rows <- list()
for (i in seq_len(nrow(gb_cells))) {
  id <- gb_cells$cell_id[i]
  cellsk <- vapply(names(gb_keys), function(k) sprintf("%s & %s & %s", tex_minus(snum(100 * get(id, k, "bias"), 2)),
                                                       num(get(id, k, "se_ratio"), 2), pct(get(id, k, "coverage"))), "")
  first <- i == 1L || gb_cells$outcome[i] != gb_cells$outcome[i - 1L]
  if (first && i > 1L) t6 <- c(t6, "\\addlinespace")
  t6 <- c(t6, sprintf("%s & %s (\\texttt{%s}) & %s \\\\", if (first) c(correct = "Additive", wrong = "Nonlinear")[[gb_cells$outcome[i]]] else "",
                      if (gb_cells$mech[i] == "ST") "Recorded" else paste("Generated,", floor_lab(gb_cells$delta[i])), id,
                      paste(cellsk, collapse = " & ")))
  for (k in names(gb_keys))
    gb_rows[[length(gb_rows) + 1L]] <- data.frame(cell_id = id, mech = gb_cells$mech[i], delta = gb_cells$delta[i], outcome = gb_cells$outcome[i],
                                                  analyst_bound = as.numeric(gb_keys[[k]]), bias = get(id, k, "bias"), mcse_bias = get(id, k, "mcse_bias"),
                                                  emp_sd = get(id, k, "emp_sd"), se_ratio = get(id, k, "se_ratio"), coverage = get(id, k, "coverage"),
                                                  mcse_cov = get(id, k, "mcse_cov"), n_cov = get(id, k, "n_cov"), stringsAsFactors = FALSE)
}
t6 <- c(t6, "\\bottomrule", "\\end{tabular}")
write_lines(t6, file.path(opt$out, "table_gbound_supp.tex"))
write_csv_plain(do.call(rbind, gb_rows), file.path(opt$out, "tmle_bounds.csv"))

# ---- appendix: the calibration convention of the reusable package ----------------------------------------------
pk <- rd(file.path(opt$`in`, "design", "design_package_convention.csv"))
PA <- pk[pk$outcome == "correct", ]; PN <- pk[pk$outcome == "wrong", ]; stopifnot(identical(PA$floor, PN$floor))
t7 <- c("\\begin{tabular}{@{}lrrrrrr@{}}", "\\toprule",
        " & \\multicolumn{3}{c}{Additive outcome} & \\multicolumn{3}{c}{Nonlinear outcome} \\\\",
        "\\cmidrule(lr){2-4}\\cmidrule(l){5-7}",
        "Floor $\\delta$ & Study engine & Package & Difference, pp & Study engine & Package & Difference, pp \\\\", "\\midrule")
dpp <- function(x) { s <- formatC(100 * x, format = "f", digits = 4)                 # signed, and a rounded zero without a sign
  if (as.numeric(s) == 0) "0.0000" else tex_minus(if (as.numeric(s) > 0) paste0("+", s) else s) }
for (i in seq_len(nrow(PA)))
  t7 <- c(t7, sprintf("%s & %s & %s & %s & %s & %s & %s \\\\", floor_lab(PA$floor[i]),
                      num(PA$truth_study_engine[i], 6), num(PA$truth_package_convention[i], 6),
                      dpp(PA$truth_package_convention[i] - PA$truth_study_engine[i]),
                      num(PN$truth_study_engine[i], 6), num(PN$truth_package_convention[i], 6),
                      dpp(PN$truth_package_convention[i] - PN$truth_study_engine[i])))
t7 <- c(t7, "\\bottomrule", "\\end{tabular}")
write_lines(t7, file.path(opt$out, "table_package_supp.tex"))

# ---- appendix: supplementary check of the IPW limit (very large datasets; new datasets of the study's size) ----
chk_path <- file.path(opt$`in`, "design", "design_ipw_check.csv")
if (file.exists(chk_path)) {
  chk <- rd(chk_path)
  if (!all(c("n_attempted", "r_version") %in% names(chk)))
    stop(chk_path, " lacks the columns n_attempted and r_version; regenerate it with revision/R/05b_ipw_limit_check.R", call. = FALSE)
  stopifnot(length(unique(chk$r_version)) == 1L)
  big <- chk[chk$check == "large_m", ]; fin <- chk[chk$check == "study_size", ]
  stopifnot(length(unique(fin$n_attempted)) == 1L, all(fin$n_datasets <= fin$n_attempted), all(big$n_datasets == big$n_attempted))
  t8 <- c("\\begin{tabular}{@{}llrrrrrr@{}}", "\\toprule",
          " & & & \\multicolumn{1}{c}{Very large} & \\multicolumn{4}{c}{Datasets of $n$ rows} \\\\", "\\cmidrule(l){5-8}",
          "Outcome & Floor $\\delta$ & Limit & datasets & Archived & Follow-up & Follow-up $J$ & Coverage, follow-up (\\%) \\\\", "\\midrule")
  main_records <- rd(file.path(opt$`in`, "records_main.csv.gz"))
  # Recreate the recorded follow-up seed ranges. Compare like cells and count a
  # shared seed only once, retaining the follow-up because only its aggregate is saved.
  cmp <- list()
  for (oc in c("correct", "wrong")) {
    S <- tab[tab$outcome == oc & !is.na(tab$cell_id), ]
    for (i in seq_len(nrow(S))) {
      b <- big[big$outcome == oc & abs(big$floor - S$floor[i]) < 1e-9, ]; f <- fin[fin$outcome == oc & abs(fin$floor - S$floor[i]) < 1e-9, ]
      stopifnot(nrow(b) == 1L, nrow(f) == 1L, abs(b$limit_bias - S$limit_bias_ipw[i]) < 1e-12)
      bm <- function(x, se, d = 3) sprintf("%s (%s)", pp3(x), formatC(100 * se, format = "f", digits = d))
      t8 <- c(t8, sprintf("%s & %s & %s & %s & %s & %s & %s & %s \\\\", if (i == 1L) c(correct = "Additive", wrong = "Nonlinear")[[oc]] else "",
                          floor_lab(S$floor[i]), pp3(S$limit_bias_ipw[i]), bm(b$mean_bias, b$mcse), bm(S$saved_bias_ipw[i], S$saved_mcse_bias_ipw[i]),
                          bm(f$mean_bias, f$mcse), f$n_datasets, pct(f$coverage)))
      rec <- main_records[main_records$cell_id == S$cell_id[i], ]
      overlap <- rec$seed_data %in% seq.int(f$seed_first, length.out = f$n_attempted)
      valid <- is.finite(rec$est_ipw)
      stopifnot(nrow(rec) == 1000L, !anyDuplicated(rec$seed_data), sum(valid) == S$saved_n_ipw[i])
      risk_target <- S$truth[i]
      stopifnot(abs(mean(rec$est_ipw[valid]) - risk_target - S$saved_bias_ipw[i]) < 1e-12)
      keep <- valid & !overlap
      n_unique <- sum(keep) + f$n_datasets
      one_per_seed <- (sum(rec$est_ipw[keep] - risk_target) + f$n_datasets*f$mean_bias)/n_unique
      cmp[[length(cmp) + 1L]] <- data.frame(outcome = oc, floor = S$floor[i], limit_bias = S$limit_bias_ipw[i],
                                            large_m_bias = b$mean_bias, large_m_mcse = b$mcse, large_m_rows = b$rows_per_dataset, large_m_datasets = b$n_datasets,
                                            archived_bias = S$saved_bias_ipw[i], archived_mcse = S$saved_mcse_bias_ipw[i], archived_n = S$saved_n_ipw[i],
                                            new_bias = f$mean_bias, new_mcse = f$mcse, new_n = f$n_datasets, new_attempted = f$n_attempted,
                                            new_coverage = f$coverage, r_version = f$r_version,
                                            z_new_vs_limit = (f$mean_bias - S$limit_bias_ipw[i]) / f$mcse,
                                            z_large_m_vs_limit = (b$mean_bias - S$limit_bias_ipw[i]) / b$mcse,
                                            matching_seeds = sum(overlap), matching_finite_archived = sum(overlap & valid),
                                            unique_seed_n = n_unique, unique_seed_bias = one_per_seed,
                                            stringsAsFactors = FALSE)
    }
    if (oc == "correct") t8 <- c(t8, "\\addlinespace")
  }
  t8 <- c(t8, "\\bottomrule", "\\end{tabular}")
  write_lines(t8, file.path(opt$out, "table_ipwcheck_supp.tex"))
  write_csv_plain(do.call(rbind, cmp), file.path(opt$out, "ipw_check_comparison.csv"))
} else stop("missing ", chk_path, " (shipped input; regenerate with revision/R/05b_ipw_limit_check.R)", call. = FALSE)

# ---- figure -----------------------------------------------------------------------------------------------
open_pdf(file.path(opt$out, "fig_clipping.pdf"), width = 7.8, height = 3.4, pointsize = 10)
layout(matrix(c(1, 2), nrow = 1), widths = c(1, 1.12))
par(mar = c(3.8, 4.2, 2.0, 0.8), mgp = c(2.5, 0.7, 0), las = 1)
plot(NA, xlim = c(0, 1), ylim = c(0, max(hist$count) * 1.52), xlab = "Fitted propensity in the source cohort",
     ylab = "Patients", xaxs = "i", yaxs = "i", bty = "l")
rect(hist$bin_lower, 0, hist$bin_upper, hist$count, col = "grey80", border = "white", lwd = 0.5)
fl <- c(0.05, 0.10, 0.20); lt <- c(1, 2, 3)
for (j in seq_along(fl)) abline(v = c(fl[j], 1 - fl[j]), lty = lt[j], col = "grey20")
legend("topright", cex = 0.85, lty = lt, col = "grey20", title = "Floor and ceiling", bg = "white", box.col = "white",
       legend = sprintf("%.2f: %s%% of patients moved", fl, formatC(100 * A$rows_touched[match(fl, A$floor)], format = "f", digits = 1)))
mtext("A. Where the floors act", side = 3, adj = 0, line = 0.6, font = 2, cex = 0.95)

x <- seq_len(nrow(A)); cols <- c("#0072B2", "#D55E00")
yl <- range(100 * c(A$limit_bias_ipw, N$limit_bias_ipw, A$saved_bias_ipw + 1.96 * A$saved_mcse_bias_ipw,
                    N$saved_bias_ipw + 1.96 * N$saved_mcse_bias_ipw, A$saved_bias_ipw - 1.96 * A$saved_mcse_bias_ipw), na.rm = TRUE)
plot(NA, xlim = c(0.7, nrow(A) + 0.3), ylim = yl + c(-0.08, 0.12) * diff(yl), xaxt = "n", bty = "l",
     xlab = "Propensity floor of the generated-treatment design", ylab = "Bias of normalized IPW (percentage points)")
axis(1, at = x, labels = floor_lab(A$floor)); abline(h = 0, col = "grey60")
draw <- function(d, col, pch, off) {
  lines(x, 100 * d$limit_bias_ipw, col = col, lwd = 1.4); points(x, 100 * d$limit_bias_ipw, col = col, pch = 4, cex = 0.9, lwd = 1.2)
  ok <- !is.na(d$saved_bias_ipw)
  segments(x[ok] + off, 100 * (d$saved_bias_ipw - 1.96 * d$saved_mcse_bias_ipw)[ok], x[ok] + off,
           100 * (d$saved_bias_ipw + 1.96 * d$saved_mcse_bias_ipw)[ok], col = col, lwd = 1.2)
  points(x[ok] + off, 100 * d$saved_bias_ipw[ok], col = col, pch = pch, cex = 1.15, bg = "white", lwd = 1.4)
}
draw(A, cols[1], 16, -0.1); draw(N, cols[2], 24, 0.1)
legend("topleft", bty = "n", cex = 0.85, col = c(cols, "grey30", "grey30"), pch = c(16, 24, 4, NA), lty = c(NA, NA, 1, 1),
       pt.bg = "white", pt.lwd = 1.3, lwd = c(NA, NA, 1.4, 1.2),
       legend = c("Additive outcome, simulated", "Nonlinear outcome, simulated", "Calculated large-sample limit", "95% Monte Carlo interval"))
mtext("B. What the floors do to IPW", side = 3, adj = 0, line = 0.6, font = 2, cex = 0.95)
invisible(dev.off())

show <- data.frame(outcome = tab$outcome, floor = tab$floor, touched_pct = 100 * tab$rows_touched, tv = tab$tv_from_unclipped,
                   V = tab$efficiency_bound_V, limit_pp = 100 * tab$limit_bias_ipw, saved_pp = 100 * tab$saved_bias_ipw,
                   mcse_pp = 100 * tab$saved_mcse_bias_ipw, z = tab$z_ipw, cov_ipw = tab$saved_cov_ipw, cov_tmle_sl = tab$saved_cov_tmle_sl)
print(format(show, digits = 4), row.names = FALSE)
print(format(lim[lim$mech == "ST" | lim$delta == 0.05, c("cell_id", "key", "limit_bias", "saved_bias", "saved_mcse", "z")], digits = 3), row.names = FALSE)
cat("wrote clipping products to", opt$out, "\n")
