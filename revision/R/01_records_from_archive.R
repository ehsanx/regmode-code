#!/usr/bin/env Rscript
# OPTIONAL raw-record path. Reads the archived per-task chunk files (*.rds) of the main run and
# of the cross-fit run and writes disclosure-safe replicate-level records: one row per simulated
# dataset, holding point estimates and standard errors only (no patient rows, no covariates).
#
#   Rscript revision/R/01_records_from_archive.R \
#       --main-archive <dir with cNN_chunkNNN.rds and kNNN_XX_chunkNNN.rds> \
#       --crossfit-archive <dir with cf_*_chunkNNN.rds> \
#       --out <dir>            # default: revision/inputs
#
# Outputs: records_main.csv.gz, records_crossfit.csv.gz, cells.csv, archive_provenance.csv

source(file.path(Sys.getenv("REVISION_DIR", "revision"), "R", "00_common.R"))
opt <- parse_args(list(main_archive = NA, crossfit_archive = NA, out = file.path(revision_dir(), "inputs")))
if (is.na(opt$main_archive) || is.na(opt$crossfit_archive))
  stop("give --main-archive and --crossfit-archive (directories of chunk .rds files)", call. = FALSE)
ensure_dir(opt$out)

key_pkgs <- c("tmle", "SuperLearner", "glmnet", "earth", "ranger", "dbarts", "MatchIt", "gam", "nnls")

read_archive <- function(dir, pattern, experiment) {
  files <- sort(list.files(dir, pattern = pattern, full.names = TRUE))
  if (!length(files)) stop("no chunk files matching ", pattern, " in ", dir, call. = FALSE)
  recs <- vector("list", length(files)); prov <- vector("list", length(files))
  for (i in seq_along(files)) {
    r  <- readRDS(files[i])
    id <- r$cell$cell_id
    nr <- nrow(r$est)
    ck <- if (!is.null(r$coarsen_K)) r$coarsen_K else if (!is.null(r$cell$coarsen_K)) r$cell$coarsen_K else Inf
    keys <- unname(EST_KEYS[r$estimators])
    if (anyNA(keys)) stop("unknown estimator label in ", files[i])
    est <- as.data.frame(r$est); names(est) <- paste0("est_", keys)
    se  <- as.data.frame(r$se);  names(se)  <- paste0("se_",  keys)
    recs[[i]] <- cbind(
      data.frame(experiment = experiment, cell_id = id, chunk = as.integer(r$chunk),
                 rep = seq_len(nr), seed_data = as.integer(r$seed0) + seq_len(nr),
                 seed_fit = as.integer(r$seed0) + 500000L + seq_len(nr),
                 ess = as.numeric(r$ess), stringsAsFactors = FALSE),
      est, se)
    si <- r$sessionInfo
    pk <- c(si$otherPkgs, si$loadedOnly)
    ver <- vapply(pk, function(p) as.character(p$Version), "")
    prov[[i]] <- data.frame(
      experiment = experiment, file = basename(files[i]), sha256 = sha256_file(files[i]),
      cell_id = id, mech = r$cell$mech, delta = r$cell$delta,
      outcome = if (!is.null(r$cell$outcome)) r$cell$outcome else NA_character_,
      eta = if (!is.null(r$cell$eta)) r$cell$eta else NA_real_, coarsen_K = ck,
      chunk = as.integer(r$chunk), n_attempt = as.integer(if (!is.null(r$n_attempt)) r$n_attempt else nr),
      seed0 = as.integer(r$seed0), truth = r$truth,
      worker_fail = if (!is.null(r$worker_fail)) as.integer(r$worker_fail) else NA_integer_,
      slQ_fail = if (!is.null(r$slQ_fail)) as.integer(r$slQ_fail) else NA_integer_,
      slG_fail = if (!is.null(r$slG_fail)) as.integer(r$slG_fail) else NA_integer_,
      cores = if (!is.null(r$cores)) as.integer(r$cores) else NA_integer_,
      secs = as.numeric(r$secs), sl_V = as.integer(r$sl_V), sl_lib = paste(r$sl_lib, collapse = " "),
      estimators = paste(r$estimators, collapse = " "),
      R_version = si$R.version$version.string, platform = si$platform,
      os = if (!is.null(si$running)) si$running else NA_character_,
      pkg_versions = paste(sprintf("%s=%s", key_pkgs, ifelse(is.na(ver[key_pkgs]), "absent", ver[key_pkgs])),
                           collapse = " "),
      plasmode_pkg_loaded = any(tolower(names(pk)) == "plasmode"),
      all_pkgs = paste(sort(names(pk)), collapse = " "),
      stringsAsFactors = FALSE)
  }
  # chunks of one cell may carry different estimator sets only across experiments, never within
  cols <- unique(unlist(lapply(recs, names)))
  recs <- lapply(recs, function(d) { d[setdiff(cols, names(d))] <- NA_real_; d[cols] })
  rec <- do.call(rbind, recs); pv <- do.call(rbind, prov)
  rec <- rec[order(rec$cell_id, rec$chunk, rec$rep), ]
  rec$dataset <- stats::ave(seq_len(nrow(rec)), rec$cell_id, FUN = seq_along)
  front <- c("experiment", "cell_id", "dataset", "chunk", "rep", "seed_data", "seed_fit", "ess")
  list(rec = rec[c(front, setdiff(names(rec), front))], prov = pv[order(pv$cell_id, pv$chunk), ])
}

main <- read_archive(opt$main_archive, "^(c[0-9]+|k[0-9]+_[A-Z]+)_chunk[0-9]+\\.rds$", "main")
cf   <- read_archive(opt$crossfit_archive, "^cf_.*_chunk[0-9]+\\.rds$", "crossfit")

cells_from <- function(pv) {
  do.call(rbind, lapply(split(pv, pv$cell_id), function(p) data.frame(
    experiment = p$experiment[1], cell_id = p$cell_id[1], mech = p$mech[1], delta = p$delta[1],
    outcome = p$outcome[1], eta = p$eta[1], coarsen_K = p$coarsen_K[1], truth = p$truth[1],
    truth_constant_across_chunks = length(unique(p$truth)) == 1L,
    n_chunks = nrow(p), n_attempt = sum(p$n_attempt),
    worker_fail = sum(p$worker_fail), slQ_fail = sum(p$slQ_fail), slG_fail = sum(p$slG_fail),
    core_seconds_upper = sum(p$secs * ifelse(is.na(p$cores), NA, p$cores)),
    stringsAsFactors = FALSE)))
}
cells <- rbind(cells_from(main$prov), cells_from(cf$prov))
# the cross-fit cells were run with the additive outcome surface at eta = 1 (scenarios.R)
cells$outcome[cells$experiment == "crossfit" & is.na(cells$outcome)] <- "correct"
cells$eta[cells$experiment == "crossfit" & is.na(cells$eta)] <- 1
rownames(cells) <- NULL

write_csv_gz(main$rec, file.path(opt$out, "records_main.csv.gz"))
write_csv_gz(cf$rec,   file.path(opt$out, "records_crossfit.csv.gz"))
write_csv_plain(cells, file.path(opt$out, "cells.csv"))
write_csv_plain(rbind(main$prov, cf$prov), file.path(opt$out, "archive_provenance.csv"))

# exact text round trip of every double
chk <- function(orig, path) {
  back <- read_csv_gz(path)
  num <- names(orig)[vapply(orig, is.double, logical(1))]
  all(vapply(num, function(v) identical(orig[[v]], as.numeric(back[[v]])), logical(1)))
}
cat(sprintf("main: %d chunk files, %d cells, %d datasets | exact round trip: %s\n",
            nrow(main$prov), length(unique(main$rec$cell_id)), nrow(main$rec),
            chk(main$rec, file.path(opt$out, "records_main.csv.gz"))))
cat(sprintf("crossfit: %d chunk files, %d cells, %d datasets | exact round trip: %s\n",
            nrow(cf$prov), length(unique(cf$rec$cell_id)), nrow(cf$rec),
            chk(cf$rec, file.path(opt$out, "records_crossfit.csv.gz"))))
cat("archived Plasmode package loaded in any chunk session: ",
    any(main$prov$plasmode_pkg_loaded, cf$prov$plasmode_pkg_loaded), "\n")
cat("R versions:", paste(unique(c(main$prov$R_version, cf$prov$R_version)), collapse = " | "), "\n")
cat("wrote records_main.csv.gz, records_crossfit.csv.gz, cells.csv, archive_provenance.csv to", opt$out, "\n")
