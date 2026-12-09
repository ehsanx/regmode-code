#!/usr/bin/env Rscript
# OPTIONAL cohort path. Two checks that the archived records were produced by the committed engine.
#
# (a) Shared seeds (records only). The cross-fit run and the main run used the same data and fit
#     seeds for the sampled-treatment, full-resolution, additive design. Estimators common to both
#     archives are compared on the shared datasets.
# (b) Regeneration (needs the cohort). Datasets are regenerated from the saved data seeds with
#     engine/regular_plasmode.R, and every estimator without a random component (unadjusted,
#     g-computation, propensity subclassification, IPW, and AIPW/TMLE with logistic nuisances) is
#     recomputed with engine/estimators.R and compared with the archived values.
#
#   Rscript revision/R/06_verify_regeneration.R --cohort <path/to/rhc.rds> \
#       [--cells c01,c02,c05,c10,k006_ST,k045_ST,cf_ST_fine,cf_GT05_fine] [--n 40] \
#       [--engine engine] [--in revision/inputs] [--out revision/inputs/design]
#
# Output: verification_regeneration.csv (aggregate agreement statistics only).

source(file.path(Sys.getenv("REVISION_DIR", "revision"), "R", "00_common.R"))
opt <- parse_args(list(cohort = NA, engine = file.path(dirname(revision_dir()), "engine"),
                       `in` = file.path(revision_dir(), "inputs"),
                       out = file.path(revision_dir(), "inputs", "design"),
                       cells = "c01,c02,c05,c10,k006_ST,k045_ST,cf_ST_fine,cf_GT05_fine", n = "40"))
if (is.na(opt$cohort)) stop("give --cohort <path to rhc.rds> (see data-raw/prepare_rhc.R)", call. = FALSE)
ensure_dir(opt$out)
main <- read_csv_gz(file.path(opt$`in`, "records_main.csv.gz"))
cf   <- read_csv_gz(file.path(opt$`in`, "records_crossfit.csv.gz"))
cells <- read.csv(file.path(opt$`in`, "cells.csv"), stringsAsFactors = FALSE)
cells$coarsen_K[is.na(cells$coarsen_K)] <- Inf
out_rows <- list()
add <- function(...) out_rows[[length(out_rows) + 1L]] <<- data.frame(..., stringsAsFactors = FALSE)

# ---- (a) shared seeds between the two archives ----------------------------------------------------
a <- main[main$cell_id == "c01", ]; b <- cf[cf$cell_id == "cf_ST_fine", ]
s <- intersect(a$seed_data, b$seed_data); a <- a[match(s, a$seed_data), ]; b <- b[match(s, b$seed_data), ]
stopifnot(identical(a$seed_fit, b$seed_fit))
for (k in c("tmle_glm", "tmle_sl", "aipw_sl")) for (what in c("est", "se")) {
  x <- a[[paste0(what, "_", k)]]; y <- b[[paste0(what, "_", k)]]
  add(check = "shared_seeds_c01_vs_cf_ST_fine", cell_id = "c01|cf_ST_fine", key = k, quantity = what,
      n_compared = length(s), n_both_missing = sum(is.na(x) & is.na(y)), n_one_missing = sum(is.na(x) != is.na(y)),
      n_identical = sum(x == y, na.rm = TRUE), max_abs_diff = max(c(0, abs(x - y)), na.rm = TRUE))
}

# ---- (b) regeneration from seeds -------------------------------------------------------------------
Sys.setenv(REGMODE_ENGINE = opt$engine)
source(file.path(opt$engine, "regular_plasmode.R"))
source(file.path(opt$engine, "estimators.R"))
source(file.path(revision_dir(), "R", "engine_ids.R"))
obj <- readRDS(opt$cohort); rhc <- obj$data; vars <- obj$vars
det <- list(unadj = est_unadj, gcomp = est_gcomp, subclass = est_match, ipw = est_ipw,
            aipw = est_aipw, tmle_glm = est_tmle_glm)
N <- as.integer(opt$n)
for (cid in strsplit(opt$cells, ",")[[1]]) {
  cl <- cells[cells$cell_id == cid, ]
  rec <- if (cl$experiment == "crossfit") cf[cf$cell_id == cid, ] else main[main$cell_id == cid, ]
  rec <- rec[order(rec$dataset), ][seq_len(min(N, nrow(rec))), ]
  gen <- build_cell_generator(list(outcome = cl$outcome, eta = cl$eta, coarsen_K = cl$coarsen_K), rhc, vars)
  keys <- names(det)[paste0("est_", names(det)) %in% names(rec)]
  est <- se <- matrix(NA_real_, nrow(rec), length(keys), dimnames = list(NULL, keys)); ess <- rep(NA_real_, nrow(rec))
  for (j in seq_len(nrow(rec))) {
    set.seed(rec$seed_data[j])
    d <- if (identical(cl$mech, "ST")) sample_treatment_plasmode(gen) else regular_plasmode(gen, delta = cl$delta)
    ess[j] <- d$ess
    f <- tryCatch(fit_nuis(d), error = function(e) NULL)
    if (is.null(f)) next
    for (k in keys) { r <- tryCatch(det[[k]](d, f), error = function(e) c(NA_real_, NA_real_)); est[j, k] <- r[1]; se[j, k] <- r[2] }
  }
  for (k in keys) for (what in c("est", "se")) {
    x <- if (what == "est") est[, k] else se[, k]; y <- rec[[paste0(what, "_", k)]]
    add(check = "regenerated_from_seed", cell_id = cid, key = k, quantity = what, n_compared = nrow(rec),
        n_both_missing = sum(is.na(x) & is.na(y)), n_one_missing = sum(is.na(x) != is.na(y)),
        n_identical = sum(x == y, na.rm = TRUE), max_abs_diff = max(c(0, abs(x - y)), na.rm = TRUE))
  }
  if (identical(cl$mech, "GT"))
    add(check = "regenerated_from_seed", cell_id = cid, key = "weights", quantity = "ess", n_compared = nrow(rec),
        n_both_missing = sum(is.na(ess) & is.na(rec$ess)), n_one_missing = sum(is.na(ess) != is.na(rec$ess)),
        n_identical = sum(ess == rec$ess, na.rm = TRUE), max_abs_diff = max(c(0, abs(ess - rec$ess)), na.rm = TRUE))
  cat(sprintf("%-13s regenerated %d datasets\n", cid, nrow(rec)))
}
res <- do.call(rbind, out_rows)
write_csv_plain(res, file.path(opt$out, "verification_regeneration.csv"))
print(res, row.names = FALSE)
bad <- res$n_one_missing > 0 | res$max_abs_diff > 1e-8
if (any(bad)) stop("regeneration check failed for ", sum(bad), " rows", call. = FALSE)
cat("regeneration check passed: max abs difference", format(max(res$max_abs_diff), digits = 3), "\n")
