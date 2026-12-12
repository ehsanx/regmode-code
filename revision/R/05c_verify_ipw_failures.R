#!/usr/bin/env Rscript
# Recover the bootstrap indices for each attempted study-size IPW check. Refit only
# datasets where an indicator was constant and reconcile counts cell by cell.
# Rscript revision/R/05c_verify_ipw_failures.R --cohort data/rhc.rds
source(file.path(Sys.getenv("REVISION_DIR", "revision"), "R", "00_common.R"))
opt <- parse_args(list(cohort = NA, engine = file.path(dirname(revision_dir()), "engine"),
                       check = file.path(revision_dir(), "inputs", "design", "design_ipw_check.csv")))
if (is.na(opt$cohort)) stop("Supply --cohort <path to rhc.rds>")
source(file.path(opt$engine, "regular_plasmode.R"))
source(file.path(opt$engine, "estimators.R"))
source(file.path(revision_dir(), "R", "engine_ids.R"))
obj <- readRDS(opt$cohort)
cells <- subset(read.csv(opt$check), check == "study_size")
stopifnot(nrow(cells) > 0, all(cells$rows_per_dataset == nrow(obj$data)))
for (outcome in unique(cells$outcome)) {
  gen <- build_cell_generator(list(outcome = outcome, eta = 1, coarsen_K = Inf), obj$data, obj$vars)
  n <- gen$n
  binary <- apply(gen$Z, 2, function(x) length(unique(x)) == 2L)
  groups <- lapply(which(binary), function(j) {
    subset_rows <- gen$Z[, j] == gen$Z[1, j]
    if (sum(subset_rows) > n / 2) subset_rows <- !subset_rows
    which(subset_rows)
  })
  for (i in which(cells$outcome == outcome)) {
    cell <- cells[i, ]
    failed <- 0L
    for (j in seq_len(cell$n_attempted)) {
      seed <- cell$seed_first + j - 1L
      set.seed(seed)
      counts <- tabulate(sample.int(n, n, replace = TRUE), nbins = n)
      totals <- vapply(groups, function(rows) sum(counts[rows]), 0)
      if (!any(totals == 0 | totals == n)) next
      set.seed(seed)
      d <- regular_plasmode(gen, delta = cell$floor)
      X <- cbind(1, d$Z)
      fit <- suppressWarnings(glm.fit(X, d$a, family = binomial()))
      g <- clip(as.vector(plogis(X %*% fit$coefficients)))
      stopifnot(fit$rank < ncol(X), anyNA(fit$coefficients), all(is.na(est_ipw(d, list(g = g)))))
      failed <- failed + 1L
    }
    expected <- cell$n_attempted - cell$n_datasets
    cat(sprintf("%s floor %.2f: %d attempts, %d missing, %d reproduced from constant indicators\n",
                outcome, cell$floor, cell$n_attempted, expected, failed))
    stopifnot(failed == expected)
  }
}

