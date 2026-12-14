# Reuse the production summaries with an explicit reference archive. All SEs in
# the input are per dataset. A bootstrap sample always resamples whole pairs.
source(file.path(Sys.getenv("REVISION_DIR","revision"),"R","00_common.R"))
opt <- parse_args(list(input=file.path(revision_dir(),"inputs"),out=file.path(revision_dir(),"generated")))
inp <- if (is.null(opt[["in"]])) opt$input else opt[["in"]]
ensure_dir(opt$out)
out <- function(key) file.path(opt$out,key)
write_result <- function(x,name) write_csv_plain(x,out(paste0("group_",name,".csv")))
get_input <- function(file,dir="grouped") read.csv(file.path(inp,dir,paste0(file,".csv")))
release <- file.path(revision_dir(),"grouped")
source(file.path(release,"R","summaries.R"))
manifest <- get_input("manifest")
TRUTH <- manifest$truths
ARMS <- c("A","B","C")
stopifnot(nrow(manifest)==1,manifest$release==content_hash(file.path(release,"SHA256SUMS"))[["sha256"]],
          manifest$code==readLines(file.path(release,"data","source.txt"),n=1L),manifest$bound==.025,
          manifest$GT_floor==.05,manifest$datasets_per_design==500,manifest$chunk_count==32,
          abs(TRUTH-.13046340616482865)<1e-14,nrow(get_input("chunks"))==32)
versions <- get_input("versions")
stopifnot(identical(versions$observed,c("4.4.0","2.1.1","2.0-42","5.0","5.3.6","0.18.0","0.9-32","4.7.2","1.6")))
z <- read_csv_gz(file.path(inp,"grouped","records.csv.gz"))
arc <- read_csv_gz(file.path(inp,"records_crossfit.csv.gz"))
stopifnot(nrow(z)==3000,all(table(z$design,z$arm)==500),all(table(z$seed_data,z$arm)==1),
          all(z$seed_fit==z$seed_data+c(A=5e5,B=6e5,C=7e5)[z$arm]),
          all(z$seed_data==ifelse(z$design=="ST",1e8,2e8)+1e6*z$chunk+z$rep),
          all(z$dataset==32*(z$chunk-1)+z$rep),!any(z$smoke),all(z$truth==TRUTH),
          all(z$learner_errors==0),all(z$rows==5735),all(z$se_tmle>0 & z$se_aipw>0))
grouped <- subset(z,arm=="C")
stopifnot(all(grouped$heldout_rows_with_training_copy_g==0 & grouped$heldout_rows_with_training_copy_Q==0),
          all(grouped$inner_splits_checked==50 & grouped$penalty_splits_checked==600))
S <- summarize_fits(z,arc)
stopifnot(nrow(S$armA_by_seed)==4000, all(S$armA_by_seed$abs_difference==0),
          all(get_input("armA_coverage_check")$changed==0))
for(nm in setdiff(names(S),"armA_by_seed")){
  k <- get_input(nm)
  same <- all.equal(k,S[[nm]],check.attributes=FALSE,tolerance=1e-11)
  if(!isTRUE(same)) stop(nm,": ",paste(same,collapse=" "))
  write_result(S[[nm]],nm)
}
cat("Verified production summaries, split checks and 4,000 replay values.\n")
support <- subset(get_input("design_support","design"),outcome=="correct" & is.infinite(K))
stopifnot(nrow(support)==1L,support$id_width==1)
sets <- c("ST","GT"); methods <- c("tmle","aipw")
getfit <- function(d,a) arm_rows(z,d,a)
est <- function(x,k) x[[paste0("est_",k)]]
se <- function(x,k) x[[paste0("se_",k)]]
hit <- function(x,k,y=x) abs(est(x,k)-TRUTH)<=Z975*se(y,k)
rmse <- function(e) sqrt(mean(e^2))
delta <- function(x) c(diff=mean(x),mcse=sd(x)/sqrt(length(x)))
# The same starting Q is used for the two AIPW conventions.
envelope <- function(x) {
  f <- x$g_share_below_0p025+x$g_share_above_0p975
  d <- 1/(1-manifest$bound)-1
  shift <- d*f; seshift <- d*sqrt(f/(x$rows-1))
  margin <- Z975*x$se_aipw-abs(x$est_aipw-TRUTH)
  D <- shift+Z975*seshift
  c(low=sum(margin>=D),high=sum(margin>=-D),shift_pp=100*max(shift),se_shift_pp=100*max(seshift))
}
fixed_target <- function(x,k) {
  e <- est(x,k); s <- se(x,k); n <- length(e)
  lo <- e-Z975*s; hi <- e+Z975*s
  inc <- c(rep(1,n),rep(-1,n))
  K <- max(cumsum(inc[order(c(lo,hi),-inc)]))
  stopifnot(K==max(vapply(lo,function(v)sum(lo<=v & hi>=v),integer(1))))
  upper <- if(K==n) 1 else qbeta(1-.05/6,K+1,n-K)
  area <- pmax(0,pmin(hi,support$id_upper)-pmax(lo,support$id_lower))/support$id_width
  c(coverage=mean(hit(x,k)),K=K,peak=K/n,upper=upper,shared=mean(abs(e-TRUTH)<=Z975*sd(e)),
    area=mean(area),wide=sum(hi-lo>=.05))
}
# Keep the RNG order explicit for reproducible percentile intervals.
RNGkind("Mersenne-Twister","Inversion","Rejection")
set.seed(20261213)
hybrid <- boot <- warn <- sensitivity <- bounds <- peaks <- fits <- paired <- list()
for(d in sets){
  b <- getfit(d,"B"); g <- getfit(d,"C")
  ar <- arc[match(b$seed_data,arc$seed_data),]
  stopifnot(all(ar$cell_id==if(d=="ST") "cf_ST_fine" else "cf_GT05_fine"),
            all(ar$dataset==b$dataset),identical(b$seed_data,g$seed_data))
  clean <- b$warnings_rank==0 & g$warnings_rank==0
  for(a in ARMS){
    v <- getfit(d,a)
    warn[[paste(d,a)]] <- data.frame(design=d,arm=a,rank=sum(v$warnings_rank>0),
                 extreme=sum(v$warnings_extreme_glm>0),convergence=sum(v$warnings_convergence>0))
    bounds[[paste(d,a)]] <- data.frame(design=d,arm=a,t(envelope(v)),tmle=sum(hit(v,"tmle")),aipw=sum(hit(v,"aipw")))
    diff <- v$est_tmle-v$est_aipw
    reg <- lm(diff~tmle_epsilon_treated+tmle_epsilon_untreated,data=v)
    fits[[paste(d,a)]] <- data.frame(design=d,arm=a,intercept=coef(reg)[1],treated=coef(reg)[2],
        untreated=coef(reg)[3],r2=summary(reg)$r.squared,sd=100*sd(diff),residual=100*sd(resid(reg)),
        t(delta(100*(hit(v,"tmle")-hit(v,"aipw")))))
  }
  for(k in methods){
    key <- paste(d,k)
    if(d=="ST") for(a in ARMS) peaks[[paste(k,a)]] <- data.frame(estimator=k,arm=a,t(fixed_target(getfit(d,a),k)))
    ins <- abs(est(ar,paste0(k,"_sl"))-TRUTH)<=Z975*se(ar,paste0(k,"_sl"))
    hybrid[[key]] <- data.frame(design=d,estimator=k,insample=mean(ins),
       BB=mean(hit(b,k)),BC=mean(hit(b,k,g)),CB=mean(hit(g,k,b)),CC=mean(hit(g,k)),
       t(delta(100*(hit(g,k)-ins))),medianB=median(abs(est(b,k)-TRUTH)),medianC=median(abs(est(g,k)-TRUTH)))
    sensitivity[[key]] <- data.frame(design=d,estimator=k,n=sum(clean),
       B=sum(hit(b,k)[clean]),C=sum(hit(g,k)[clean]),t(delta(100*(hit(g,k)-hit(b,k))[clean])))
    x <- 100*(est(b,k)-TRUTH); y <- 100*(est(g,k)-TRUTH)
    statistic <- function(i) c(SD=sd(y[i])-sd(x[i]),RMSE=rmse(y[i])-rmse(x[i]))
    reps <- replicate(4000,statistic(sample.int(500,500,TRUE)))
    q <- t(apply(reps,1,quantile,probs=c(.025,.975),type=7))
    boot[[key]] <- data.frame(design=d,estimator=k,measure=rownames(reps),change=statistic(1:500),
                              mcse=apply(reps,1,sd),lower=q[,1],upper=q[,2])
  }
  paired[[d]] <- data.frame(design=d,t(delta(100*((hit(g,"tmle")-hit(g,"aipw"))-
                                                  (hit(b,"tmle")-hit(b,"aipw"))))))
}
H <- rbind_all(hybrid); P <- rbind_all(peaks); E <- rbind_all(bounds); F <- rbind_all(fits)
W <- rbind_all(warn); Tboot <- rbind_all(boot); Rsub <- rbind_all(sensitivity); Gap <- rbind_all(paired)
for(n in c("hybrid","peaks","bounds","fits","warn","boot","sensitivity","paired")) write_result(rbind_all(get(n)),n)
stopifnot(all(P$K==c(271,265,454,422,421,466)),all(E$low==c(375,377,456,477,480,479)),
          all(E$high==c(424,420,459,483,482,482)),all(H$insample==c(.314,.586,.944,.95)),
          all(H$BC==c(.652,.912,.964,.958)),all(H$CB==c(.73,.774,.968,.96)),
          abs(Gap$mcse[1]-2.6749637)<1e-6)
b <- getfit("ST","B"); g <- getfit("ST","C")
p <- 1-(1-1/5735)^4588
lambda <- data.frame(seen=p,brier=1-sqrt((mean(b$g_brier)/mean(g$g_brier)-1+p)/p),
  received=(mean(b$g_observed_arm_mean)-mean(g$g_observed_arm_mean))/(p*(1-mean(g$g_observed_arm_mean))))
write_result(lambda,"lambda")
V <- get_input("variance","projection"); M <- get_input("mixture","projection"); N <- get_input("nonlinear","projection")
stopifnot(all(V$rank==67),all(abs(V$corrected-V$naive-V$covtwice-V$extra)<1e-11),
          all(abs(V$r-sqrt(V$naive/V$corrected))<1e-10),abs(V$r[5]-1)<1e-10,abs(V$r[6]-1.02214)<1e-5,
          abs(M$received[2]-mean(b$g_observed_arm_mean))<1e-9,
          max(N$qscore,N$gscore)<1e-7,round(lambda$brier,3)==.644,round(lambda$received,3)==.654)
source(file.path(revision_dir(),"R","09f_pairs.R"))
source(file.path(revision_dir(),"R","09c_checks.R"))
source(file.path(revision_dir(),"R","09d_group_displays.R"))
