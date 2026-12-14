#!/usr/bin/env Rscript
# Compare the products of two builds, for example a fresh rebuild against the products that were
# used to typeset the paper.
#
#   Rscript revision/R/12_compare_outputs.R --a <dir> --b <dir> [--out <csv>]
#
# Tables (.tex) and data (.csv) must be identical byte for byte. Figure PDFs embed their creation
# time and are therefore compared page by page after rasterization with `pdftoppm` (poppler); if
# that program is not available they are reported as "not compared". build_info.csv,
# provenance.tex and MANIFEST.csv describe the build itself (code revision, hashes of the figure
# files) and are reported separately; the two manifests are also compared row by row, so that a
# difference in an input or code file is visible. Exit status 1 if any table, data file or figure
# differs.

source(file.path(Sys.getenv("REVISION_DIR", "revision"), "R", "00_common.R"))
opt <- parse_args(list(a = NA, b = NA, out = NA))
if (is.na(opt$a) || is.na(opt$b)) stop("give --a <dir> and --b <dir>", call. = FALSE)
sha <- function(p) {
  if (exists("sha256sum", envir = asNamespace("tools"), inherits = FALSE))
    return(unname(get("sha256sum", envir = asNamespace("tools"))(p)))
  sha256_file(p)
}
qt <- function(x) shQuote(x, type = if (.Platform$OS.type == "windows") "cmd" else "sh")
have_ppm <- nzchar(Sys.which("pdftoppm"))
raster_hash <- function(pdf) {
  tmp <- tempfile("ras"); dir.create(tmp); on.exit(unlink(tmp, recursive = TRUE))
  st <- suppressWarnings(system2("pdftoppm", c("-r", "100", "-png", qt(pdf), qt(file.path(tmp, "p"))), stdout = FALSE, stderr = FALSE))
  png <- sort(list.files(tmp, full.names = TRUE))
  if (!identical(st, 0L) || !length(png)) return(NA_character_)
  paste(vapply(png, sha, ""), collapse = "+")
}
meta <- c("MANIFEST.csv", "build_info.csv", "provenance.tex")
fa <- list.files(opt$a, recursive = TRUE); fb <- list.files(opt$b, recursive = TRUE)
rows <- lapply(sort(union(fa, fb), method = "radix"), function(f) {
  pa <- file.path(opt$a, f); pb <- file.path(opt$b, f)
  status <- if (!file.exists(pa)) "only in b" else if (!file.exists(pb)) "only in a" else if (identical(sha(pa), sha(pb))) "identical" else
    if (grepl("\\.pdf$", f)) {
      if (!have_ppm) "not compared (pdftoppm not found)" else {
        ha <- raster_hash(pa); hb <- raster_hash(pb)
        if (is.na(ha) || is.na(hb)) "not compared (rasterization failed)" else if (identical(ha, hb)) "identical pages" else "DIFFERENT"
      }
    } else "DIFFERENT"
  data.frame(file = f, kind = if (f %in% meta) "build record" else if (grepl("\\.pdf$", f)) "figure" else "table or data",
             status = status, stringsAsFactors = FALSE)
})
res <- do.call(rbind, rows)
if (!is.na(opt$out)) write_csv_plain(res, opt$out)
core <- res[res$kind != "build record", ]
print(table(kind = res$kind, status = res$status))
bad <- core[!core$status %in% c("identical", "identical pages"), ]
if (nrow(bad)) { cat("\nNot identical:\n"); print(bad, row.names = FALSE) }
br <- res[res$kind == "build record" & res$status != "identical", ]
if (nrow(br)) cat("\nBuild records that differ (expected when the code revision or the figure files differ):",
                  paste(br$file, collapse = ", "), "\n")
cat(sprintf("\n%d tables and data files identical byte for byte; %d figures with identical pages; %d other.\n",
            sum(core$status == "identical" & core$kind == "table or data"),
            sum(core$kind == "figure" & core$status %in% c("identical", "identical pages")), nrow(bad)))

# The two manifests, row by row. Builds of the same revision from the same inputs differ only in the
# rows of the figure files (their hashes include the creation time) and, if the revision, branch or
# state of the working tree differs, in the rows of build_info.csv and provenance.tex.
ma <- file.path(opt$a, "MANIFEST.csv"); mb <- file.path(opt$b, "MANIFEST.csv")
if (file.exists(ma) && file.exists(mb)) {
  A <- read.csv(ma, stringsAsFactors = FALSE); B <- read.csv(mb, stringsAsFactors = FALSE)
  key <- function(d) paste(d$role, d$file, sep = ": ")
  both <- intersect(key(A), key(B)); a <- A[match(both, key(A)), ]; b <- B[match(both, key(B)), ]
  dif <- both[a$sha256 != b$sha256 | a$bytes != b$bytes]
  only <- c(setdiff(key(A), key(B)), setdiff(key(B), key(A)))
  cat(sprintf("\nManifests: %d rows in a, %d rows in b, %d in both; %d differ (%d of them figure files).\n",
              nrow(A), nrow(B), length(both), length(dif), sum(grepl("[.]pdf$", dif))))
  other <- dif[!grepl("[.]pdf$", dif)]
  if (length(other)) cat("Rows that differ and are not figure files:\n  ", paste(other, collapse = "\n  "), "\n", sep = "")
  if (length(only)) cat("Rows in one manifest only:\n  ", paste(only, collapse = "\n  "), "\n", sep = "")
}
if(!file.exists(ma) || !file.exists(mb) || length(only) ||
   length(setdiff(other,paste0("output: ",meta))) || nrow(bad)) quit(status = 1L)
