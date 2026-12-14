# The scientific grid, the replay reference, and the rules shared by worker and aggregator.
source("R/00_common.R")
STUDY <- trimws(readLines("data/source.txt", n = 1L))
TRUTH <- 0.13046340616482865
ARMS <- c("A","B","C")
LIBRARY <- c("SL.mean","SL.glm","SL.glmnet","SL.earth","SL.ranger","tmle.SL.dbarts2")
VERSIONS <- c(tmle="2.1.1", SuperLearner="2.0-40", glmnet="5.0", earth="5.3.5",
              ranger="0.18.0", dbarts="0.9-32", MatchIt="4.7.2", nnls="1.6")
GRID <- data.frame(task = 1:32, design = rep(c("ST","GT"), each = 16),
                   chunk = rep(1:16, 2), n = rep(c(rep(32L,15),20L),2))
GRID$seed0 <- ifelse(GRID$design=="ST", 1e8, 2e8) + 1e6 * GRID$chunk
GRID$file <- sprintf("%s_chunk%02d.rds", GRID$design, GRID$chunk)
ARCH <- read.csv("data/replay.csv", stringsAsFactors=FALSE)
expected <- unlist(Map(function(s,n) s + seq_len(n), GRID$seed0, GRID$n))
ARCH <- ARCH[order(ARCH$seed_data), ]
stopifnot(nrow(ARCH)==1000L, !anyDuplicated(ARCH$seed_data), all(ARCH$seed_data==expected),
          all(ARCH$seed_fit==expected+500000), all(ARCH$dataset==rep(1:500,2)),
          all(ARCH$chunk==rep(GRID$chunk,GRID$n)), all(ARCH$rep==sequence(GRID$n)),
          all(ARCH$cell_id==rep(c("cf_ST_fine","cf_GT05_fine"), each=500)),
          all(is.finite(as.matrix(ARCH[,7:10]))), all(ARCH$se_tmle_cf>0 & ARCH$se_aipw_cf>0))
for(k in c("tmle","aipw")) {
  hit <- abs(ARCH[[paste0("est_",k,"_cf")]] - TRUTH) <= 1.96 * ARCH[[paste0("se_",k,"_cf")]]
  stopifnot(all(c(sum(hit[1:500]),sum(hit[501:1000])) == if(k=="tmle") c(250,482) else c(401,480)))
}
cores <- function() {
  v <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK","1"))
  stopifnot(length(v)==1L, v>=1L)
  if (.Platform$OS.type == "windows") 1L else v
}
pkg_versions <- function() {
  vapply(names(VERSIONS), function(n) {
    file <- file.path(find.package(n), "DESCRIPTION")
    as.character(read.dcf(file,fields="Version")[1])
  }, "")
}
build_id <- function() {
  if (!file.exists("SHA256SUMS")) stop("Missing release manifest")
  sha256_file("SHA256SUMS")
}
stamp <- function() list(release=build_id(), code=STUDY, r=as.character(getRversion()),
                         platform=R.version$platform, packages=pkg_versions(), rng=RNGkind())
save_atomic <- function(x, path) {
  dir.create(dirname(path), recursive=TRUE, showWarnings=FALSE)
  tmp <- tempfile(tmpdir=dirname(path))
  on.exit(unlink(tmp), add=TRUE)
  saveRDS(x,tmp)
  if(file.exists(path) || !file.rename(tmp,path)) stop("Cannot publish new file ",path)
}
chunk_path <- function(g, dir="output/full") file.path(dir,g$file)
check_records <- function(r,g,smoke=FALSE,ids=seq_len(g$n)) {
  # Exact matching prevents swaps of chunks, missing seeds, and duplicates passing total counts.
  stopifnot(is.data.frame(r),nrow(r)==3L*length(ids), all(r$design==g$design),
            all(r$chunk==g$chunk), all(r$smoke==smoke),is.logical(r$smoke),
            identical(as.character(r$arm),rep(ARMS,length(ids))),
            all(r$rep==rep(ids,each=3L)),all(r$dataset==(g$chunk-1)*32+r$rep),
            all(r$seed_data==g$seed0+rep(ids,each=3L)),
            all(r$seed_fit==r$seed_data+rep(c(5e5,6e5,7e5),length(ids))),
            all(abs(r$truth-TRUTH)<1e-12),all(r$rows==5735L),
            all(r$distinct_patients>0 & r$distinct_patients<=r$rows),
            all(r$heldout_rows_with_training_copy_Q[r$arm=="C"]==0),
            all(r$heldout_rows_with_training_copy_g[r$arm=="C"]==0),
            all(r$inner_splits_checked[r$arm=="C"]==50L),
            all(r$penalty_splits_checked[r$arm=="C"]==600L))
  for(k in c("tmle","aipw")) {
    s <- r[[paste0("se_",k)]]
    stopifnot(all(!is.finite(s) | s>=0))
  }
  invisible(TRUE)
}
validate <- function(x,g,meta,smoke=FALSE,ids=seq_len(g$n)) {
  stopifnot(identical(x$meta, meta),identical(x$smoke,smoke),
            identical(x$library, if(smoke) LIBRARY[1:3] else LIBRARY),
            identical(x$task,g$task),identical(x$arms,ARMS),
            all(c("seed_fit","dataset","design","rep","chunk","seed_data","arm","smoke","truth","rows",
                  "distinct_patients","est_tmle","se_tmle","est_aipw","se_aipw",
                  "inner_splits_checked","penalty_splits_checked","heldout_rows_with_training_copy_Q",
                  "heldout_rows_with_training_copy_g","g_logloss","g_brier","q_logloss","g_share_below_0p025",
                  "g_share_above_0p975","tmle_epsilon_untreated","tmle_epsilon_treated","learner_errors",
                  "warnings_rank","warnings_convergence","warnings_extreme_glm",
                  "weight_g_ranger","weight_Q_ranger","weight_g_dbarts","weight_Q_dbarts",
                  "weight_Q_glm","weight_g_glm") %in% names(x$records)))
  check_records(x$records,g,smoke,ids)
}
