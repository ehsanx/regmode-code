#!/usr/bin/env Rscript
# OPTIONAL raw-record path. Compares the study engine in this repository with the copies of the
# engine that sit next to the archived runs (the directories that were uploaded to the cluster).
# The archived chunk files record session information and seeds but no source revision, so this
# comparison is the available evidence that the archived results were produced by this code.
#
# For every function and every other top-level object defined by the engine files, the parsed
# definition (formal arguments and body, without comments, whitespace or source references) is
# compared across trees. Only the comparison table is written.
#
#   Rscript revision/R/01b_compare_engine_trees.R --trees <dir1>,<dir2> [--labels main,crossfit] \
#       [--engine engine] [--out revision/inputs]
#
# Each <dir> is a directory that contains regular_plasmode.R, estimators.R, sl_nuisance.R,
# scenarios.R, deps.R and arc_runs/R_regmode/run.R: first the engine directory uploaded for the main and resolution runs, then the one
# uploaded for the out-of-fold run. The labels (not the paths) are written to the output.
# Output: engine_tree_comparison.csv

source(file.path(Sys.getenv("REVISION_DIR", "revision"), "R", "00_common.R"))
opt <- parse_args(list(trees = NA, labels = "main,crossfit", engine = file.path(dirname(revision_dir()), "engine"),
                       out = file.path(revision_dir(), "inputs")))
if (is.na(opt$trees)) stop("give --trees <dir1>,<dir2> (the engine directories of the archived runs)", call. = FALSE)
trees <- c(opt$engine, strsplit(opt$trees, ",")[[1]])
labels <- strsplit(opt$labels, ",")[[1]]
if (length(labels) != length(trees) - 1L) stop("--labels must name each directory given in --trees", call. = FALSE)
missing_dir <- trees[!dir.exists(trees)]
if (length(missing_dir)) stop("not a directory: ", paste(missing_dir, collapse = ", "), call. = FALSE)
FILES <- c("regular_plasmode.R", "estimators.R", "sl_nuisance.R", "scenarios.R", "deps.R",
           file.path("arc_runs", "R_regmode", "run.R"))        # the per-task worker (seed rule)

# name -> canonical text of each top-level assignment in a file
definitions <- function(path) {
  ex <- parse(path, keep.source = FALSE)
  out <- list()
  for (e in ex) {
    if (is.call(e) && (identical(e[[1]], as.name("<-")) || identical(e[[1]], as.name("="))) && is.name(e[[2]])) {
      out[[as.character(e[[2]])]] <- paste(deparse(e[[3]], width.cutoff = 500L), collapse = "\n")
    } else {
      key <- paste0("(statement) ", substr(paste(deparse(e, width.cutoff = 500L), collapse = " "), 1L, 60L))
      out[[key]] <- paste(deparse(e, width.cutoff = 500L), collapse = "\n")
    }
  }
  out
}
rows <- list()
for (f in FILES) {
  defs <- lapply(trees, function(t) { p <- file.path(t, f); if (file.exists(p)) definitions(p) else NULL })
  names_all <- unique(unlist(lapply(defs, names)))
  for (nm in names_all) {
    txt <- lapply(defs, function(d) if (is.null(d)) NA_character_ else if (is.null(d[[nm]])) NA_character_ else d[[nm]])
    ref <- txt[[1]]
    same <- vapply(txt[-1], function(x) !is.na(x) && !is.na(ref) && identical(x, ref), logical(1))
    present <- !vapply(txt[-1], is.na, logical(1))
    rows[[length(rows) + 1L]] <- data.frame(
      file = f, object = nm, is_function = any(grepl("^function", unlist(txt[!vapply(txt, is.na, logical(1))]))),
      in_repository = !is.na(ref), n_archive_trees = length(trees) - 1L,
      present_in_archives = sum(present), identical_in_archives = sum(same),
      archives_present = paste(labels[present], collapse = "+"), archives_identical = paste(labels[same], collapse = "+"),
      stringsAsFactors = FALSE)
  }
}
cmp <- do.call(rbind, rows)
write_csv_plain(cmp, file.path(opt$out, "engine_tree_comparison.csv"))
fn <- cmp[cmp$is_function, ]
cat(sprintf("%d top-level objects in %d files; %d functions.\n", nrow(cmp), length(FILES), nrow(fn)))
cat(sprintf("functions identical in all %d archive trees: %d of %d\n", length(trees) - 1L,
            sum(fn$identical_in_archives == fn$n_archive_trees), nrow(fn)))
cat(sprintf("functions identical in every archive tree that defines them: %d of %d\n",
            sum(fn$identical_in_archives == fn$present_in_archives & fn$present_in_archives > 0), nrow(fn)))
d <- cmp[cmp$identical_in_archives < cmp$n_archive_trees, ]
if (nrow(d)) { cat("objects that differ or are absent in at least one archive tree:\n"); print(d, row.names = FALSE) }
cat("wrote", file.path(opt$out, "engine_tree_comparison.csv"), "\n")
