#!/usr/bin/env Rscript
# Summary of the patient-grouped fold experiment (PROTOCOL.md, section 5).
#
#   Rscript revision/experiment/grouped_fold_summary.R [--in revision/experiment/output] \
#       [--records revision/inputs] [--out revision/experiment/summary]
#
# Completeness rule: performance is reported only when all 16 chunks of both designs are present,
# complete, fitted with the full learner library, and contain arms A, B and C. For a smoke run or
# an incomplete run this script prints a technical status and writes no performance numbers.

source(file.path(Sys.getenv("REVISION_DIR", "revision"), "R", "00_common.R"))
opt <- parse_args(list(`in` = file.path(revision_dir(), "experiment", "output"),
                       records = file.path(revision_dir(), "inputs"),
                       out = file.path(revision_dir(), "experiment", "summary")))
files <- list.files(opt$`in`, pattern = "[.]rds$", full.names = TRUE)
if (!length(files)) { cat("STATUS: no output files in", opt$`in`, "- the experiment has not been run.\n"); quit(save = "no") }
res <- lapply(files, readRDS)
is_smoke <- vapply(res, function(r) isTRUE(r$smoke), logical(1))

technical_status <- function(rs, label) {
  rec <- do.call(rbind, lapply(rs, `[[`, "records"))
  fin <- is.finite(rec$est_aipw) & is.finite(rec$se_aipw) & is.finite(rec$est_tmle) & is.finite(rec$se_tmle)
  cat(sprintf("STATUS (%s): %d dataset-arm fits in %d file(s); all estimates and standard errors finite: %s\n",
              label, nrow(rec), length(rs), all(fin)))
  for (a in sort(unique(rec$arm))) {
    r <- rec[rec$arm == a, ]
    cat(sprintf("  arm %s: %d fits; share of held-out rows with a training copy of their patient: %.3f (outcome folds), %.3f (propensity folds)\n",
                a, nrow(r), mean(r$heldout_rows_with_training_copy_Q), mean(r$heldout_rows_with_training_copy_g)))
  }
  invisible(rec)
}
if (any(is_smoke)) {
  technical_status(res[is_smoke], "smoke run, reduced learner library")
  cat("  A smoke run checks that the code executes. It is not a result and no performance is reported.\n")
}
full <- res[!is_smoke]
expected <- as.vector(outer(c("ST", "GT"), 1:16, function(d, k) sprintf("%s_%02d", d, k)))
have <- vapply(full, function(r) sprintf("%s_%02d", r$design, r$chunk), "")
complete <- length(full) == 32L && setequal(have, expected) &&
  all(vapply(full, function(r) isTRUE(r$complete_chunk) && setequal(r$arms, c("A", "B", "C")) && length(r$library) == 6L, logical(1)))
if (!complete) {
  if (length(full)) technical_status(full, "full learner library, INCOMPLETE")
  cat(sprintf("STATUS: %d of 32 complete chunk files with arms A, B and C. The experiment is incomplete; no performance is reported.\n",
              sum(vapply(full, function(r) isTRUE(r$complete_chunk) && setequal(r$arms, c("A", "B", "C")), logical(1)))))
  quit(save = "no")
}

# ---- complete run -------------------------------------------------------------------------------------
ensure_dir(opt$out)
rec <- do.call(rbind, lapply(full, `[[`, "records"))
stopifnot(all(table(rec$design, rec$arm) == 500L))
wide <- function(design, arm) { r <- rec[rec$design == design & rec$arm == arm, ]; r[order(r$seed_data), ] }

# arm A against the archived records
arch <- read_csv_gz(file.path(opt$records, "records_crossfit.csv.gz"))
chk <- do.call(rbind, lapply(c("ST", "GT"), function(dg) {
  a <- wide(dg, "A"); b <- arch[arch$cell_id == c(ST = "cf_ST_fine", GT = "cf_GT05_fine")[[dg]], ]; b <- b[match(a$seed_data, b$seed_data), ]
  stopifnot(!anyNA(b$seed_data))
  cmp <- function(x, y) c(max_abs_diff = max(abs(x - y), na.rm = TRUE), n_within_1e8 = sum(abs(x - y) < 1e-8, na.rm = TRUE))
  data.frame(design = dg, quantity = c("est_tmle", "se_tmle", "est_aipw", "se_aipw"),
             rbind(cmp(a$est_tmle, b$est_tmle_cf), cmp(a$se_tmle, b$se_tmle_cf), cmp(a$est_aipw, b$est_aipw_cf), cmp(a$se_aipw, b$se_aipw_cf)))
}))
write_csv_plain(chk, file.path(opt$out, "armA_vs_archive.csv"))

perf_rows <- list(); con_rows <- list()
for (dg in c("ST", "GT")) for (k in c("tmle", "aipw")) {
  truth <- unique(rec$truth[rec$design == dg]); stopifnot(length(truth) == 1L)
  for (a in c("A", "B", "C")) {
    r <- wide(dg, a); p <- perf(r[[paste0("est_", k)]], r[[paste0("se_", k)]], truth)
    perf_rows[[length(perf_rows) + 1L]] <- cbind(data.frame(design = dg, estimator = k, arm = a, stringsAsFactors = FALSE), as.data.frame(p))
  }
  for (pr in list(c("B", "C"), c("A", "B"), c("A", "C"))) {
    x <- wide(dg, pr[1]); y <- wide(dg, pr[2]); stopifnot(identical(x$seed_data, y$seed_data))
    d <- paired_cov_diff(x[[paste0("est_", k)]], x[[paste0("se_", k)]], y[[paste0("est_", k)]], y[[paste0("se_", k)]], truth)
    con_rows[[length(con_rows) + 1L]] <- data.frame(design = dg, estimator = k, contrast = paste(pr[2], "minus", pr[1]),
                                                    n_pairs = d$n, coverage_first = d$cov_a, coverage_second = d$cov_b,
                                                    difference = d$diff, mcse = d$mcse, stringsAsFactors = FALSE)
  }
}
perf_tab <- do.call(rbind, perf_rows); con <- do.call(rbind, con_rows)
inter <- do.call(rbind, lapply(c("tmle", "aipw"), function(k) {
  s <- con[con$estimator == k & con$contrast == "C minus B", ]
  data.frame(estimator = k, interaction = s$difference[s$design == "ST"] - s$difference[s$design == "GT"],
             se = sqrt(sum(s$mcse^2)), stringsAsFactors = FALSE)
}))
diag_cols <- c("heldout_rows_with_training_copy_g", "g_logloss", "g_brier", "q_logloss", "g_observed_arm_mean", "g_share_below_0p025",
               "g_share_above_0p975", "weight_g_ranger", "weight_g_dbarts", "weight_Q_ranger", "tmle_epsilon_untreated", "tmle_epsilon_treated")
diag <- aggregate(rec[diag_cols], rec[c("design", "arm")], mean, na.rm = TRUE)
write_csv_plain(perf_tab, file.path(opt$out, "performance_by_arm.csv"))
write_csv_plain(con, file.path(opt$out, "paired_coverage_contrasts.csv"))
write_csv_plain(inter, file.path(opt$out, "interaction.csv"))
write_csv_plain(diag, file.path(opt$out, "diagnostics_by_arm.csv"))
print(format(perf_tab[c("design", "estimator", "arm", "n_cov", "bias", "emp_sd", "se_ratio", "coverage", "mcse_cov")], digits = 3), row.names = FALSE)
print(format(con, digits = 3), row.names = FALSE); print(format(inter, digits = 3), row.names = FALSE)
cat("wrote summaries to", opt$out, "\n")
