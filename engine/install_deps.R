args <- commandArgs(FALSE)
here <- tryCatch(dirname(normalizePath(sub("^--file=", "", args[grep("^--file=", args)]))),
                 error = function(e) "engine")
source(file.path(here, "deps.R"))

d <- regmode_deps()
if (length(d$unknown_learners))
  message("note: learners with no known package mapping (assumed base/SuperLearner): ",
          paste(d$unknown_learners, collapse = ", "))
pkgs <- d$packages
need <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(need)) {
  message("installing missing: ", paste(need, collapse = ", "))
  install.packages(need, repos = "https://cloud.r-project.org")
} else {
  message("all dependencies already installed: ", paste(pkgs, collapse = ", "))
}
