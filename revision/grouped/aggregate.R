#!/usr/bin/env Rscript
source("R/config.R")
source("R/summaries.R")
summarize_complete <- function(input,output,meta,threshold) {
  files <- list.files(input, pattern="[.]rds$")
  if(length(files)!=nrow(GRID) || !setequal(files,GRID$file))
    stop("Missing or unexpected files. Need all 32 full chunks. No summary produced.")
  chunks <- lapply(GRID$task,function(i) {
    g <- GRID[i,]; z <- readRDS(chunk_path(g,input))
    validate(z,g,meta)
    z
  })
  r <- rbind_all(lapply(chunks, function(x) x$records))
  stopifnot(nrow(r)==3000L,all(table(r$design,r$arm)==500L))
  out <- summarize_fits(r)
  cv <- out$paired_coverage_contrasts
  focus <- cv[cv$contrast=="C minus B",]
  focus$threshold_pp <- threshold
  focus$point_at_least_threshold <- focus$difference>=threshold
  focus$conservative_lower_at_least_threshold <- focus$conservative_lo>=threshold
  focus$interval_inside_plus_minus_5 <- focus$conservative_lo > -5 & focus$conservative_hi < 5
  out$primary <- focus
  out$records <- r
  replay_verdict <- function(est,se) ifelse(is.finite(est)&is.finite(se),
                                           as.integer(abs(est-TRUTH)<=Z975*se), NA_integer_)
  a <- r[r$arm=="A",]
  b <- ARCH[match(a$seed_data,ARCH$seed_data),]
  out$armA_coverage_check <- rbind_all(lapply(c("tmle","aipw"),function(k) {
    original <- replay_verdict(b[[paste0("est_",k,"_cf")]],b[[paste0("se_",k,"_cf")]])
    now <- replay_verdict(a[[paste0("est_",k)]],a[[paste0("se_",k)]])
    rbind_all(lapply(c("ST","GT"),function(d) {
      ix <- a$design==d
      data.frame(design=d, estimator=k, archived_pct=100*mean(original[ix]),
                 replayed_pct=100*mean(now[ix],na.rm=TRUE), missing=sum(is.na(now[ix])),
                 changed=sum(now[ix]!=original[ix],na.rm=TRUE))
    }))
  }))
  out$chunks <- rbind_all(lapply(chunks,function(x)
    data.frame(task=x$task,job=x$job,workers=x$cores,seconds=x$elapsed,
               file=GRID$file[x$task],sha256=sha256_file(chunk_path(GRID[x$task,],input)))))
  out$versions <- data.frame(package=c("R",names(VERSIONS)),archived=c("4.4.0",unname(VERSIONS)),
                             observed=c(meta$r,unname(meta$packages)))
  out$manifest <- data.frame(code=meta$code, release=meta$release, platform=meta$platform,
                   rng=paste(meta$rng,collapse="/"), arms="A B C",library=paste(LIBRARY,collapse=" "),
                   datasets_per_design=500L,chunk_count=32L, truths=TRUTH,
                   outer=5L,inner=5L,penalty=10L,GT_floor=.05, bound=.025, minimum_pp=threshold,
                   seed_offsets="A +500000 B +600000 C +700000")
  flags <- c(
    if(any(!out$armA_by_seed$agree_1e8)) "Inspect arm A replay differences before interpreting contrasts.",
    if(any(out$versions$archived!=out$versions$observed)) "Software versions differ from archive.",
    if(any(cv$dropped>0)) "Missing intervals. Paired contrasts condition on joint returns.",
    if(any(r$warnings_rank>0)) "Rank warnings occurred. Check frequencies across arms in records.csv.",
    if(any(r$learner_errors>0)) "Some ensemble members reported fit errors. Inspect learner_errors.",
    if(any(!is.finite(out$diagnostics_by_arm$mean))) "Some nuisance diagnostics were unavailable.")
  if(dir.exists(output)) stop("Results already exist. Use a fresh results directory.")
  stage <- tempfile("staging-",tmpdir=dirname(output))
  stopifnot(dir.create(stage))
  for(nm in names(out)) write_csv_plain(out[[nm]],file.path(stage,paste0(nm,".csv")))
  writeLines(c("COMPLETE. 2 designs x 500 datasets x 3 attempted arms.",
     "Read armA_vs_archive.csv and versions.csv first. Primary contrasts and interaction in percentage points.",
     "B and C share an outer-fold convention. C groups source patients at all levels.",
     "MC intervals are marginal for each contrast. See README_RUN.md before interpretation.",
     if(length(flags)) flags else "No automated replay, version, return or diagnostic flags."),
     file.path(stage,"STATUS.txt"))
  stopifnot(file.rename(stage,output))
  cat("Complete. Results:",output,"\n")
  invisible(out)
}
if (sys.nframe()==0L) {
  meta <- stamp()
  smoke <- file.path("output/smoke",paste0(meta$release,".rds"))
  if(!file.exists(smoke)) stop("No matching smoke test. No results produced.")
  checked <- readRDS(smoke)
  stopifnot(isTRUE(checked$passed),identical(checked$meta,meta))
  threshold <- as.numeric(readLines("output/threshold_pp",n=1))
  stopifnot(is.finite(threshold),threshold>0,threshold<=100)
  summarize_complete("output/full","output/results",meta,threshold)
}
