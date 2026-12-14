#!/usr/bin/env Rscript
# Build manifest: what the tables, figures and numbers were built from, and with what.
#
#   Rscript revision/R/11_manifest.R [--in revision/inputs] [--out revision/generated]
#
# Written to --out:
#   build_info.csv   code revision (git), state of the working tree, R version, platform
#   provenance.tex   the same facts as LaTeX macros, read by the appendix
#   MANIFEST.csv     role, relative path, size and SHA-256 of every input file (--in), every code
#                    file (revision/, engine/, data-raw/), the published summary files and every
#                    output file (--out)
# MANIFEST.csv does not list itself, so there is no circular hash. It contains no date and no
# machine-specific path: two builds of the same revision from the same inputs give the same
# manifest, except for the hashes of the figure PDFs, which embed their creation time (compare
# those with revision/R/12_compare_outputs.R).
#
# Text files are hashed, and measured, after converting CR LF to LF. Git may check the same
# committed file out with either line ending (core.autocrlf, .gitattributes), and a hash of the raw
# bytes would then depend on the machine. The value in the manifest is therefore the SHA-256 of
# the file as committed with LF line endings; it equals `git show <revision>:<path> | sha256sum`
# for a file stored with LF. A file is treated as text when its first 8,000 bytes contain no NUL
# byte, the rule that git itself uses; the column `content` says which rule was applied.

source(file.path(Sys.getenv("REVISION_DIR", "revision"), "R", "00_common.R"))
opt <- parse_args(list(`in` = file.path(revision_dir(), "inputs"), out = file.path(revision_dir(), "generated")))
root <- dirname(revision_dir())

listing <- function(dir, role, prefix = "", keep = function(f) rep(TRUE, length(f))) {
  if (!dir.exists(dir)) return(NULL)
  f <- list.files(dir, recursive = TRUE, all.files = FALSE, no.. = TRUE)
  f <- sort(f[keep(f)], method = "radix")
  if (!length(f)) return(NULL)
  h <- vapply(file.path(dir, f), content_hash, c(bytes = "", sha256 = "", content = ""))
  data.frame(role = role, file = paste0(prefix, f), bytes = as.numeric(h["bytes", ]),
             sha256 = unname(h["sha256", ]), content = unname(h["content", ]), stringsAsFactors = FALSE, row.names = NULL)
}

# ---- code revision ------------------------------------------------------------------------------
qt <- function(x) shQuote(x, type = if (.Platform$OS.type == "windows") "cmd" else "sh")
git <- function(...) {
  out <- tryCatch(suppressWarnings(system2("git", c("-C", qt(root), ...), stdout = TRUE, stderr = FALSE)),
                  error = function(e) character())
  if (!is.null(attr(out, "status")) && attr(out, "status") != 0) character() else out
}
# A zip unpacked in a different repository must not inherit the enclosing HEAD.
rev_full <- if (file.exists(file.path(root, ".git"))) git("rev-parse", "HEAD") else character()
marker <- file.path(root, "REVISION.txt")
export_id <- if (file.exists(marker)) readLines(marker, n = 1L, warn = FALSE) else character()
exported <- length(export_id) == 1L && grepl("^[0-9a-f]{40}$", export_id)
have_git <- length(rev_full) == 1L && grepl("^[0-9a-f]{40}$", rev_full)
branch <- if (have_git) git("rev-parse", "--abbrev-ref", "HEAD") else character()
if (identical(branch, "HEAD")) branch <- "unknown (checked out by commit)"   # detached checkout: no branch name
dirty  <- if (have_git) git("status", "--porcelain", "--", "revision", "engine", "data-raw", "output/results") else character()
revision_id <- if (have_git) rev_full else if (exported) export_id else "unknown"
state  <- if (!have_git && exported) "git archive (source commit only)" else if (!have_git) "not a git checkout" else if (length(dirty)) sprintf("%d uncommitted change(s) in revision/, engine/, data-raw/ or output/results/", length(dirty)) else "clean"

# ---- files -----------------------------------------------------------------------------------------
if (!have_git && exported) branch <- paste("export",substr(export_id,1,10))
# Check every distributed production component against the release, including
# the engine in its canonical location and the preserved pre-run protocol.
release_dir <- file.path(revision_dir(),"grouped")
lines <- readLines(file.path(release_dir,"SHA256SUMS"))
paths <- substring(lines,67)
files <- file.path(release_dir,paths)
engine <- startsWith(paths,"engine/")
files[engine] <- file.path(root,paths[engine])
files[paths=="PROTOCOL.md"] <- file.path(revision_dir(),"experiment","PROTOCOL.md")
provided <- file.exists(files)
required <- c("PROTOCOL.md","R/00_common.R","R/config.R","R/engine_ids.R","R/folds.R",
              "R/summaries.R","aggregate.R","data/replay.csv","data/source.txt",
              "engine/estimators.R","engine/regular_plasmode.R","engine/sl_nuisance.R","worker.R")
stopifnot(!anyDuplicated(paths),all(required %in% paths[provided]))
verified <- vapply(files[provided],function(f) content_hash(f)[["sha256"]],"")
stopifnot(all(verified==substr(lines[provided],1,64)))
write_csv_plain(data.frame(component=paths,sha256=substr(lines,1,64),
  checked=provided),file.path(opt$out,"production_sources.csv"))
own <- c("MANIFEST.csv", "build_info.csv", "provenance.tex")
norm <- function(p) normalizePath(p, winslash = "/", mustWork = TRUE)
in_dir <- norm(opt$`in`); out_dir <- norm(opt$out); rev_dir <- norm(revision_dir())
inside <- function(f, dir) startsWith(file.path(rev_dir, f), paste0(dir, "/"))
inputs  <- listing(in_dir, "input")
code    <- rbind(listing(rev_dir, "code", "revision/",                 # scripts, protocol, README: not inputs, not products
                         keep = function(f) !inside(f, in_dir) & !inside(f, out_dir) &
                           f != "grouped/data/rhc.rds" & !grepl("^(generated|inputs|experiment/output|grouped/output|grouped/engine)/", f)),
                 listing(file.path(root, "engine"), "code", "engine/"),
                 listing(file.path(root, "data-raw"), "code", "data-raw/"),
                 listing(file.path(root, "output", "results"), "published summary", "output/results/",
                         keep = function(f) grepl("[.]csv$", f)))
outputs <- listing(out_dir, "output", keep = function(f) !f %in% own)
if (is.null(inputs) || is.null(outputs) || is.null(code)) stop("no input, code or output files found", call. = FALSE)
stopifnot(!anyNA(c(inputs$sha256, code$sha256, outputs$sha256)), all(nchar(c(inputs$sha256, code$sha256, outputs$sha256)) == 64L))

n_code <- sum(code$role == "code"); n_pub <- sum(code$role == "published summary")
stopifnot(n_code + n_pub == nrow(code), n_code > 0L)
info <- data.frame(
  key = c("code_revision", "code_branch", "code_state", "R_version", "platform", "os", "cairo_pdf_device",
          "packages_used_by_the_rebuild", "input_files", "code_files", "published_summary_files", "output_files"),
  value = c(revision_id, if (length(branch) == 1L) branch else "unknown", state,
            paste(R.version$major, R.version$minor, sep = "."), R.version$platform,
            paste(Sys.info()[["sysname"]], Sys.info()[["release"]]), as.character(isTRUE(capabilities("cairo"))),
            "base R only (stats, graphics, grDevices, utils, tools)",
            nrow(inputs), n_code, n_pub, nrow(outputs) + 2L),   # + build_info.csv and provenance.tex
  stringsAsFactors = FALSE)
write_csv_plain(info, file.path(opt$out, "build_info.csv"))

tt <- function(s) gsub("_", "\\_", s, fixed = TRUE)
write_macros(c(
  codeRevision = substr(revision_id, 1L, 10L),
  codeBranch = tt(if (length(branch) == 1L) branch else "unknown"),
  codeDirtyNote = if (!have_git && exported) " (exported source archive)" else if (!have_git) " (the build directory was not a git checkout)" else if (length(dirty))
    ", with uncommitted changes in the working tree (a development build)" else "",
  buildR = paste(R.version$major, R.version$minor, sep = "."),
  nManifestInputs = nrow(inputs), nManifestCode = n_code, nManifestPublished = n_pub,
  nManifestOutputs = nrow(outputs) + 2L),
  file.path(opt$out, "provenance.tex"),
  header = "Generated by revision/R/11_manifest.R. Do not edit: rebuild with revision/build_all.R.")

man <- rbind(inputs, code, outputs, listing(out_dir, "output", keep = function(f) f %in% own[2:3]))
write_csv_plain(man, file.path(opt$out, "MANIFEST.csv"))
cat(sprintf("manifest: %d input, %d code and published-summary, %d output files; code revision %s (%s)\n", nrow(inputs), nrow(code),
            nrow(outputs) + 2L, substr(revision_id, 1L, 10L), state))
