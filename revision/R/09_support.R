#!/usr/bin/env Rscript
# Support display: how much of the sampled-treatment law consists of covariate profiles observed
# under one treatment only, the resulting identification interval, and interval coverage as the
# covariate resolution of the design increases.
#
#   Rscript revision/R/09_support.R [--in revision/inputs] [--out revision/generated]
#
# Needs performance_all.csv (script 07), design/design_support.csv and records_main.csv.gz.
# Outputs: support_table.csv, table_support.tex, fig_support.pdf, and for the appendix
#          table_support_supp.tex, table_duplicates_supp.tex, support_paired.csv, table_support_paired.tex

source(file.path(Sys.getenv("REVISION_DIR", "revision"), "R", "00_common.R"))
opt <- parse_args(list(`in` = file.path(revision_dir(), "inputs"), out = file.path(revision_dir(), "generated")))
ensure_dir(opt$out)
rd <- function(f) read.csv(f, stringsAsFactors = FALSE)
sup  <- rd(file.path(opt$`in`, "design", "design_support.csv")); sup <- sup[sup$outcome == "correct", ]
perf <- rd(file.path(opt$out, "performance_all.csv"))

cell_of <- function(K, mech) if (is.infinite(K)) c(ST = "c01", GT = "c05")[[mech]] else sprintf("k%03d_%s", as.integer(K), mech)
g <- function(cell, key, field) perf[[field]][which(perf$cell_id == cell & perf$key == key)]
tab <- do.call(rbind, lapply(seq_len(nrow(sup)), function(i) {
  K <- sup$K[i]; st <- cell_of(K, "ST"); gt <- cell_of(K, "GT")
  data.frame(K = K, n_profiles = sup$n_profiles[i], single_treatment_mass = sup$single_treatment_mass[i],
             smallest_treated_fraction = sup$overlap_floor[i], truth = sup$truth[i],
             id_lower = sup$id_lower[i], id_upper = sup$id_upper[i], cell_ST = st, cell_GT = gt,
             cov_tmle_sl_ST = g(st, "tmle_sl", "coverage"), mcse_tmle_sl_ST = g(st, "tmle_sl", "mcse_cov"),
             cov_tmle_sl_GT = g(gt, "tmle_sl", "coverage"), mcse_tmle_sl_GT = g(gt, "tmle_sl", "mcse_cov"),
             cov_aipw_sl_ST = g(st, "aipw_sl", "coverage"), cov_aipw_sl_GT = g(gt, "aipw_sl", "coverage"),
             cov_tmle_glm_ST = g(st, "tmle_glm", "coverage"), mcse_tmle_glm_ST = g(st, "tmle_glm", "mcse_cov"),
             cov_tmle_glm_GT = g(gt, "tmle_glm", "coverage"),
             ratio_tmle_sl_ST = g(st, "tmle_sl", "se_ratio"), ratio_tmle_sl_GT = g(gt, "tmle_sl", "se_ratio"),
             stringsAsFactors = FALSE)
}))
write_csv_plain(tab, file.path(opt$out, "support_table.csv"))

# Within-design comparison using joint returns from the 1,000-dataset grid.
main <- read_csv_gz(file.path(opt$`in`, "records_main.csv.gz"))
pairs <- do.call(rbind, lapply(seq_len(nrow(tab)), function(i) {
  do.call(rbind, lapply(c("ST", "GT"), function(m) {
    id <- cell_of(tab$K[i], m)
    stopifnot(abs(g(id, "tmle_sl", "truth") - tab$truth[i]) < 1e-10)
    d <- compare_estimators(main[main$cell_id == id, ], g(id, "tmle_sl", "truth"), "sl")
    data.frame(K = tab$K[i], design = m, d, logistic_n = g(id, "tmle_glm", "n_cov"),
               logistic_cov = g(id, "tmle_glm", "coverage"))
  }))
}))
write_csv_plain(pairs, file.path(opt$out, "support_paired.csv"))

klab <- function(K) ifelse(is.infinite(K), "Full", as.character(K))
tt <- c("\\begin{tabular}{@{}lccccccccc@{}}", "\\toprule",
        " & & & Smallest & & & \\multicolumn{4}{c}{Super Learner coverage (\\%)} \\\\", "\\cmidrule(l){7-10}",
        " & & & treated & Design & Identification & \\multicolumn{2}{c}{Sampled treatment} & \\multicolumn{2}{c}{Generated treatment} \\\\",
        "\\cmidrule(lr){7-8}\\cmidrule(l){9-10}",
        "Design & Profiles & $\\pi_{S}$ & fraction & truth & interval & TMLE & AIPW & TMLE & AIPW \\\\", "\\midrule")
for (i in seq_len(nrow(tab))) {
  r <- tab[i, ]
  iv <- if (r$single_treatment_mass == 0) sprintf("\\{%s\\}", num(r$truth, 3)) else
    sprintf("[%s, %s]", tex_minus(num(r$id_lower, 3)), tex_minus(num(r$id_upper, 3)))
  dlab <- if (is.infinite(r$K)) "Full resolution" else sprintf("%s strata", klab(r$K))
  tt <- c(tt, sprintf("%s & %s & %s & %s & %s & %s & %s & %s & %s & %s \\\\", dlab, format(r$n_profiles, big.mark = ","),
                      num(r$single_treatment_mass, 3), num(r$smallest_treated_fraction, 3), num(r$truth, 3), iv,
                      pct(r$cov_tmle_sl_ST), pct(r$cov_aipw_sl_ST), pct(r$cov_tmle_sl_GT), pct(r$cov_aipw_sl_GT)))
}
tt <- c(tt, "\\bottomrule", "\\end{tabular}")
write_lines(tt, file.path(opt$out, "table_support.tex"))

tp <- c("\\begin{tabular}{@{}lrrrrrr@{}}", "\\toprule",
        " & \\multicolumn{3}{c}{Sampled treatment} & \\multicolumn{3}{c}{Generated treatment} \\\\",
        "\\cmidrule(lr){2-4}\\cmidrule(l){5-7}",
        "Resolution & Pairs & Difference (MCSE) & Logistic & Pairs & Difference (MCSE) & Logistic \\\\",
        " & & pp & \\% ($J$) & & pp & \\% ($J$) \\\\", "\\midrule")
pair_cells <- function(k, m) {
  d <- pairs[pairs$K == k & pairs$design == m, ]
  stopifnot(nrow(d) == 1L)
  sprintf("%s & %s (%s) & %s (%s)", format(d$n_pairs, big.mark = ","),
          tex_minus(snum(100*d$tmle_minus_aipw, 1)), num(100*d$mcse, 1),
          pct(d$logistic_cov), format(d$logistic_n, big.mark = ","))
}
for (k in tab$K) {
  lab <- if (is.infinite(k)) "Full resolution" else paste(k, "strata")
  tp <- c(tp, sprintf("%s & %s & %s \\\\", lab, pair_cells(k, "ST"), pair_cells(k, "GT")))
}
write_lines(c(tp, "\\bottomrule", "\\end{tabular}"), file.path(opt$out, "table_support_paired.tex"))

open_pdf(file.path(opt$out, "fig_support.pdf"), width = 7.8, height = 3.4, pointsize = 10)
layout(matrix(c(1, 2), nrow = 1), widths = c(1, 1.1))
x <- seq_len(nrow(tab)); xl <- klab(tab$K); xl[xl == "Full"] <- "5,735"
par(mar = c(4.6, 4.2, 2.0, 0.8), mgp = c(2.5, 0.7, 0), las = 1)
plot(NA, xlim = c(0.6, nrow(tab) + 0.4), ylim = c(-0.5, 0.62), xaxt = "n", bty = "l",
     xlab = "", ylab = "Risk difference")
axis(1, at = x, labels = xl); abline(h = 0, col = "grey75")
mtext("Covariate profiles in the design", side = 1, line = 2.3, cex = 0.95)
rect(x - 0.16, tab$id_lower, x + 0.16, tab$id_upper, col = "grey75", border = "grey40")
points(x, tab$truth, pch = 23, bg = "black", cex = 0.95)
mass_lab <- vapply(tab$single_treatment_mass, function(m)
  sprintf("%s%%", formatC(100 * m, format = "f", digits = if (m %in% c(0, 1)) 0 else 1)), "")
text(x, pmax(tab$id_upper, tab$truth) + 0.055, mass_lab, cex = 0.82)
legend("bottomleft", bty = "n", cex = 0.85, pch = c(22, 23), pt.bg = c("grey75", "black"), col = c("grey40", "black"), pt.cex = c(1.5, 0.95),
       legend = c("Identification interval", "Design truth"))
mtext("A. What the sampled-treatment law identifies", side = 3, adj = 0, line = 0.6, font = 2, cex = 0.95)
mtext("Percentages: mass of single-treatment profiles", side = 1, line = 3.5, cex = 0.8, col = "grey30")

plot(NA, xlim = c(0.6, nrow(tab) + 0.4), ylim = c(20, 100), xaxt = "n", bty = "l", xlab = "", ylab = "Coverage of nominal 95% intervals (%)")
axis(1, at = x, labels = xl); abline(h = 95, lty = 2, col = "grey40")
mtext("Covariate profiles in the design", side = 1, line = 2.3, cex = 0.95)
ci <- function(xx, p, se, col) segments(xx, 100 * (p - 1.96 * se), xx, 100 * (p + 1.96 * se), col = col, lwd = 1.2)
# Solid lines join the designs with propensity strata; the step to full resolution is dotted
# because no design was run between 45 strata and 5,735 unique profiles.
nk <- sum(is.finite(tab$K)); seg <- function(xx, y, col) {
  lines(xx[seq_len(nk)], y[seq_len(nk)], col = col); lines(xx[nk:length(xx)], y[nk:length(xx)], col = col, lty = 3) }
seg(x + 0.1, 100 * tab$cov_tmle_sl_GT, "grey55"); ci(x + 0.1, tab$cov_tmle_sl_GT, tab$mcse_tmle_sl_GT, "grey35")
points(x + 0.1, 100 * tab$cov_tmle_sl_GT, pch = 21, bg = "white", col = "grey20", cex = 1.2, lwd = 1.3)
seg(x - 0.1, 100 * tab$cov_tmle_sl_ST, "black"); ci(x - 0.1, tab$cov_tmle_sl_ST, tab$mcse_tmle_sl_ST, "black")
points(x - 0.1, 100 * tab$cov_tmle_sl_ST, pch = 16, col = "black", cex = 1.25)
legend("bottomleft", bty = "n", cex = 0.85, pch = c(16, 21), pt.bg = "white", col = c("black", "grey20"), pt.lwd = 1.3,
       legend = c("Sampled treatment", "Generated treatment, floor 0.05"))
mtext("B. Coverage of TMLE with super learner", side = 3, adj = 0, line = 0.6, font = 2, cex = 0.95)
invisible(dev.off())

# ---- appendix: support by resolution, both outcome models --------------------------------------------
supall <- rd(file.path(opt$`in`, "design", "design_support.csv"))
ts <- c("\\begin{tabular}{@{}lrrrrrrr@{}}", "\\toprule",
        "Resolution & Profiles & \\multicolumn{2}{c}{Single treatment} & \\multicolumn{2}{c}{Mass of profiles} & $\\psi^{*}$ & Identification \\\\",
        "\\cmidrule(lr){3-4}\\cmidrule(lr){5-6}",
        " & & Number & Mass $\\pi_S$ & all treated & none treated & & interval \\\\", "\\midrule")
for (i in seq_len(nrow(supall))) {
  r <- supall[i, ]
  iv <- if (r$single_treatment_mass == 0) sprintf("\\{%s\\}", num(r$truth, 4)) else
    sprintf("[%s, %s]", tex_minus(num(r$id_lower, 4)), tex_minus(num(r$id_upper, 4)))
  lab <- if (is.infinite(r$K)) "Full resolution" else sprintf("%s strata", klab(r$K))
  if (r$outcome == "wrong") lab <- paste0(lab, ", nonlinear")
  ts <- c(ts, sprintf("%s & %s & %s & %s & %s & %s & %s & %s \\\\", lab, format(r$n_profiles, big.mark = ","),
                      format(r$n_single_treatment_profiles, big.mark = ","), num(r$single_treatment_mass, 4), num(r$treated_only_mass, 4),
                      num(r$control_only_mass, 4), num(r$truth, 4), iv))
}
ts <- c(ts, "\\bottomrule", "\\end{tabular}")
write_lines(ts, file.path(opt$out, "table_support_supp.tex"))

# ---- appendix: repeated patients across row-wise folds --------------------------------------------------
dup <- rd(file.path(opt$`in`, "design", "design_duplicates.csv"))
dq <- function(mech, q, field = "mean") as.numeric(dup[[field]][which(dup$mech == mech & dup$quantity == q)])
drow <- function(label, q, expected = NA) {
  cellf <- function(mech) sprintf("%s (%s, %s)", pct(dq(mech, q)), pct(dq(mech, q, "min")), pct(dq(mech, q, "max")))
  sprintf("%s & %s & %s & %s \\\\", label, cellf("ST"), cellf("GT"), if (is.na(expected)) "--" else pct(expected))
}
ex <- function(q) as.numeric(dup$mean[dup$quantity == q])
td <- c("\\begin{tabular}{@{}>{\\raggedright\\arraybackslash}p{0.44\\linewidth}rrr@{}}", "\\toprule",
        "Rows (\\%) & Sampled treatment & Generated treatment & Reference \\\\", "\\midrule",
        drow("whose patient appears more than once in the dataset", "dup_any", ex("dup_any_expected")),
        drow("with a copy of their patient in the training rows, folds stratified on treatment", "seen_trt_folds", ex("seen_in_training_expected_4588_draws")),
        drow("with a copy of their patient in the training rows, folds stratified on outcome", "seen_out_folds", ex("seen_in_training_expected_4588_draws")),
        drow("with a training copy that has the same treatment, folds stratified on treatment", "same_trt_copy_in_training"),
        "\\bottomrule", "\\end{tabular}")
write_lines(td, file.path(opt$out, "table_duplicates_supp.tex"))

print(format(tab[c("K", "single_treatment_mass", "smallest_treated_fraction", "id_lower", "id_upper", "cov_tmle_sl_ST",
                   "cov_tmle_sl_GT", "cov_tmle_glm_ST", "cov_tmle_glm_GT", "cov_aipw_sl_ST")], digits = 3), row.names = FALSE)
cat("wrote support products to", opt$out, "\n")
