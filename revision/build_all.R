#!/usr/bin/env Rscript
# Rebuild the results, numerical tables and data figures from the supplied inputs.
# The illustrative schematic and study design guides are typeset by LaTeX.
# No source cohort, archived chunk files or network access are needed.
#
#   Rscript revision/build_all.R [--in revision/inputs] [--out revision/generated]
#
# --in   directory with the shipped inputs (records_*.csv.gz, cells.csv, design/*.csv, ...)
# --out  directory for the products; created if missing. Use a new, empty directory to be sure
#        that nothing in it is left over from an earlier build.
#
# The script can be called from any working directory. Each step runs in a fresh R process and
# the build stops at the first step that fails.

args <- commandArgs(FALSE)
self <- normalizePath(sub("^--file=", "", grep("^--file=", args, value = TRUE)[1L]), winslash = "/", mustWork = TRUE)
rev_dir <- dirname(self)
Sys.setenv(REVISION_DIR = rev_dir)
source(file.path(rev_dir, "R", "00_common.R"))
opt <- parse_args(list(`in` = file.path(rev_dir, "inputs"), out = file.path(rev_dir, "generated")))
opt$`in` <- normalizePath(opt$`in`, winslash = "/", mustWork = TRUE)
ensure_dir(opt$out); opt$out <- normalizePath(opt$out, winslash = "/", mustWork = TRUE)

steps <- c("02_verify_summaries.R",     # the shipped records reproduce the published summary files
           "03_display1_crossfit.R",    # in-sample against out-of-fold coverage; coverage curve
           "03b_interval_widths.R",     # empirical-SD bootstrap and compatible-target averages
           "04_display2_rankings.R",    # rankings under the two outcome models
           "07_performance_all.R",      # every estimator in every cell; failures
           "08_clipping.R",             # propensity floor
           "09_support.R",              # identification and covariate resolution; repeated patients
           "09b_grouped.R",             # paired folds, diagnostics, checks and figures
           "10_numbers.R",              # every result quoted in the text
           "11_manifest.R")             # hashes, software, code revision
qt <- function(x) shQuote(x, type = if (.Platform$OS.type == "windows") "cmd" else "sh")
rscript <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
t0 <- proc.time()[["elapsed"]]
for (s in steps) {
  cat(sprintf("\n== %s\n", s))
  status <- system2(rscript, c(qt(file.path(rev_dir, "R", s)), "--in", qt(opt$`in`), "--out", qt(opt$out)))
  if (!identical(status, 0L)) stop("step failed: ", s, " (exit status ", status, ")", call. = FALSE)
}
cat(sprintf("\nBuild complete in %.0f s. Products are in %s\n", proc.time()[["elapsed"]] - t0, opt$out))
