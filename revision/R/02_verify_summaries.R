#!/usr/bin/env Rscript
# Re-aggregate the shipped replicate-level records and compare every row of the two canonical,
# committed summary files (output/results/regmode_summary.csv, crossfit_summary.csv).
#
#   Rscript revision/R/02_verify_summaries.R [--in revision/inputs] [--out <dir>] [--canonical output/results]

source(file.path(Sys.getenv("REVISION_DIR", "revision"), "R", "00_common.R"))
opt <- parse_args(list(`in` = file.path(revision_dir(), "inputs"),
                       out = file.path(revision_dir(), "generated"),
                       canonical = file.path(dirname(revision_dir()), "output", "results")))
ensure_dir(opt$out)

reagg <- function(rec, cells) {
  keys <- sub("^est_", "", grep("^est_", names(rec), value = TRUE))
  rows <- list()
  for (id in unique(rec$cell_id)) {
    r <- rec[rec$cell_id == id, ]
    truth <- cells$truth[cells$cell_id == id]
    for (k in keys) {
      e <- r[[paste0("est_", k)]]; s <- r[[paste0("se_", k)]]
      if (all(is.na(e))) next
      ok <- is.finite(e)
      cov <- if (all(is.na(s))) NA_real_ else mean(abs(e[ok] - truth) <= Z975 * s[ok], na.rm = TRUE)
      rows[[length(rows) + 1L]] <- data.frame(
        cell_id = id, key = k, reps = sum(ok), n_attempt = nrow(r), truth = truth,
        bias = mean(e[ok]) - truth, emp_sd = stats::sd(e[ok]),
        rmse = sqrt(mean((e[ok] - truth)^2)), coverage = cov, stringsAsFactors = FALSE)
    }
  }
  do.call(rbind, rows)
}

cells <- read.csv(file.path(opt$`in`, "cells.csv"), stringsAsFactors = FALSE)
cmp_one <- function(records_file, canonical_file, label) {
  rec <- read_csv_gz(file.path(opt$`in`, records_file))
  mine <- reagg(rec, cells)
  can <- read.csv(file.path(opt$canonical, canonical_file), stringsAsFactors = FALSE)
  can$key <- unname(EST_KEYS[can$estimator])
  m <- merge(can, mine, by = c("cell_id", "key"), suffixes = c(".can", ".new"), all = TRUE)
  metrics <- c("reps", "n_attempt", "truth", "bias", "emp_sd", "rmse", "coverage")
  d <- sapply(metrics, function(v) {
    a <- m[[paste0(v, ".can")]]; b <- m[[paste0(v, ".new")]]
    if (any(is.na(a) != is.na(b))) return(Inf)
    max(c(0, abs(a - b)), na.rm = TRUE)
  })
  data.frame(summary = label, canonical_file = canonical_file,
             canonical_sha256 = unname(content_hash(file.path(opt$canonical, canonical_file))["sha256"]),
             rows_canonical = nrow(can), rows_reaggregated = nrow(mine), rows_matched = sum(stats::complete.cases(m[c("reps.can", "reps.new")])),
             metric = metrics, max_abs_diff = unname(d), stringsAsFactors = FALSE)
}
res <- rbind(cmp_one("records_main.csv.gz", "regmode_summary.csv", "main + granularity"),
             cmp_one("records_crossfit.csv.gz", "crossfit_summary.csv", "cross-fit"))
res$pass <- res$max_abs_diff <= 1e-12 & res$rows_canonical == res$rows_matched
write_csv_plain(res, file.path(opt$out, "verification_summaries.csv"))
print(res[c("summary", "rows_canonical", "rows_matched", "metric", "max_abs_diff", "pass")], row.names = FALSE)
if (!all(res$pass)) stop("re-aggregated records do not reproduce the canonical summaries", call. = FALSE)
cat("OK: records reproduce all", sum(tapply(res$rows_canonical, res$summary, max)), "canonical summary rows\n")
