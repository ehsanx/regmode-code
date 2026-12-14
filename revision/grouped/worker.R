#!/usr/bin/env Rscript
# Exactly one production job per archived (design, chunk), all three arms per seed.
source("R/config.R")
args <- commandArgs(TRUE)
stopifnot(length(args)==1L, args %in% c("smoke","full"))
SMOKE <- args=="smoke"
if(!SMOKE) {
  task <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID"))
  count <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_COUNT"))
  if (!isTRUE(count==nrow(GRID)) || !task %in% GRID$task)
    stop("Expected Slurm array 1-32, including both 20-dataset tails.")
  if (.Platform$OS.type=="windows") stop("Full fitting belongs on ARC.")
}
# Load the same package set on every worker before fitting.
stopifnot(all(vapply(names(VERSIONS), requireNamespace, logical(1), quietly=TRUE)))
source("R/folds.R")
meta <- stamp()
smoke_path <- file.path("output","smoke",paste0(meta$release,".rds"))
if(!SMOKE) {
  ok <- readRDS(smoke_path)
  stopifnot(identical(ok$meta,meta),isTRUE(ok$passed))
}
obj <- readRDS("data/rhc.rds")
gen <- build_cell_generator(list(outcome="correct",eta=1,coarsen_K=Inf),obj$data,obj$vars)
stopifnot(abs(gen$truth_RD-TRUTH)<1e-12,ncol(gen$Z)==65L)
check_engine_ids(gen)
rm(obj)
job <- Sys.getenv("SLURM_JOB_ID","local")
new_result <- function(g,r) list(task=g$task,smoke=SMOKE,meta=meta,job=job,
                                  library=SL_LIB,arms=ARMS,records=r)
dispatch <- function(ids,fn) {
  out <- parallel::mclapply(ids,fn, mc.cores=min(cores(),length(ids)),mc.preschedule=FALSE,
                            mc.set.seed=FALSE)
  if(any(vapply(out,function(z) is.null(z)||inherits(z,"try-error"),logical(1)))) {
    for(x in out) if(inherits(x,"try-error")) message(as.character(x))
    stop("An execution or fold check failed. No complete chunk was published.")
  }
  out
}

if(SMOKE) {
  # Quick interface check on an artificial matrix. Exercise all six real wrappers
  # including BART and forest without fitting a full-library study dataset.
  set.seed(91219L)
  X <- as.data.frame(matrix(rnorm(240*5),240,5))
  Y <- rbinom(240,1,plogis(X$V1-X$V2))
  probe <- SuperLearner::SuperLearner(Y=Y,X=X,family=binomial(),SL.library=LIBRARY,
                  method="method.NNloglik",cvControl=list(V=2L,stratifyCV=TRUE))
  stopifnot(length(probe$coef)==6L,!any(probe$errorsInCVLibrary),!any(probe$errorsInLibrary),
            all(is.finite(probe$SL.predict)))
  rm(probe)
  cat("Six-learner interface probe passed. Testing grouped folds in both designs.\n")
  tests <- dispatch(c(1L,17L),function(i) {
    g <- GRID[i,]
    r <- fit_one(g,1L,gen)
    validate(new_result(g,r),g,meta,TRUE,1L)
    stopifnot(all(is.finite(as.matrix(r[,c("est_tmle","est_aipw","se_tmle","se_aipw",
                                    "g_logloss","q_logloss","weight_g_glm","weight_Q_glm",
                                    "tmle_epsilon_untreated","tmle_epsilon_treated")]))),
              all(r$se_tmle>0),all(r$se_aipw>0),all(r$learner_errors==0L),
              all(r$heldout_rows_with_training_copy_g[1:2]>.40),
              all(r$heldout_rows_with_training_copy_Q[1:2]>.40))
    # Under identical seeds, checking arm A instrumentation must give exactly
    # the estimates and SEs from the untouched study code in this reduced test.
    seed <- g$seed0+1L
    set.seed(seed)
    d <- draw_plasmode_with_ids(gen,g$design,if(i==17L) .05 else NA_real_)
    set.seed(seed+500000)
    invisible(fit_nuis(d)); invisible(fit_sl_nuis(d))
    ff <- list(sl_cf=fit_sl_nuis_cf(d))
    ref <- c(est_aipw_cf(d,ff),est_tmle_cf(d,ff))
    stopifnot(max(abs(ref - unlist(r[1,c("est_aipw","se_aipw","est_tmle","se_tmle")]))) < 1e-12)
    r[,c("design","arm","inner_splits_checked","penalty_splits_checked","learner_errors",
         "heldout_rows_with_training_copy_g","heldout_rows_with_training_copy_Q","elapsed")]
  })
  z <- list(meta=meta,passed=TRUE,job=job,checks=do.call(rbind,tests))
  print(z$checks,row.names=FALSE)
  if(!file.exists(smoke_path)) save_atomic(z,smoke_path)
  stopifnot(identical(readRDS(smoke_path)$meta,meta))
  cat("SMOKE PASSED. Technical checks only. No scientific results were written.\n")
} else {
  g <- GRID[task,]
  dest <- chunk_path(g)
  if(file.exists(dest)) {
    validate(readRDS(dest),g,meta)
    cat("Previously completed and validated:",dest,"\n")
    quit(save="no",status=0L)
  }
  cat("Running task",task,g$design,"chunk",g$chunk,"N",g$n,"with",cores(),"allocated cores.\n")
  dir.create("output/checkpoints",showWarnings=FALSE,recursive=TRUE)
  t0 <- proc.time()[["elapsed"]]
  parts <- dispatch(seq_len(g$n),function(j) {
    part <- file.path("output/checkpoints",sprintf("seed_%09d.rds",g$seed0+j))
    if(file.exists(part)) {
      z <- readRDS(part)
    } else {
      z <- new_result(g,fit_one(g,j,gen))
      validate(z,g,meta,FALSE,j)
      save_atomic(z,part)
    }
    validate(z,g,meta,FALSE,j)
    cat("Checked seed",g$seed0+j,"A/B/C\n")
    z$records
  })
  result <- new_result(g,do.call(rbind,parts))
  result$elapsed <- proc.time()[["elapsed"]]-t0
  result$cores <- cores()
  result$session <- sessionInfo()
  validate(result,g,meta)
  save_atomic(result,dest)
  cat("Complete:",dest,"elapsed seconds",result$elapsed,"\n")
}
