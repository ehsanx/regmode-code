# Optional. Calculate cohort expectations without drawing any new observations.
# Rscript revision/grouped/project.R path/to/rhc.rds fresh-directory
args <- commandArgs(TRUE)
stopifnot(length(args)==2)
source("revision/R/00_common.R")
source("engine/regular_plasmode.R")
source("revision/grouped/R/engine_ids.R")
ob <- readRDS(args[1]); dest <- args[2]
dir.create(dest,recursive=TRUE,showWarnings=FALSE)
stopifnot(!length(list.files(dest)))
save_table <- function(mat,name) write_csv_plain(data.frame(scenario=rownames(mat),mat,row.names=NULL),
                                                  file.path(dest,paste0(name,".csv")))
r <- read_csv_gz("revision/inputs/grouped/records.csv.gz")
t <- unique(r$truth)
g <- build_cell_generator(list(outcome="correct",eta=1,coarsen_K=Inf),ob$data,ob$vars)
n <- g$n; A <- g$A; ps <- g$ps; iq=seq_len(n)
q0 <- plogis(g$lp(0,iq)); q1 <- plogis(g$lp(1,iq)); stopifnot(abs(mean(q1-q0)-t)<1e-12)
# calculate via conditional variance given W,A and a Bernoulli indicator S for recognition
X=rbind(cbind(1,1,g$Z),cbind(1,0,g$Z))
q=c(q1,q0);vv=q*(1-q)
clip=function(v,l) pmax(l,pmin(1-l,v))
pred=function(prob=A,gs=ps,gm=ps,p=0,bd=.025){
  w=c(prob,1-prob)/n
  info=crossprod(X,(w*vv)*X)
  stopifnot(qr(info)$rank==ncol(X))
  des=colSums(c(vv[1:n],-vv[n+1:n])*X)/n
  sc=function(v){a=clip(v,bd); c(1/a,-1/(1-a))}
  h1=sc(gm); h0=sc(gs)
  h=p*h1+(1-p)*h0; v_h=p*(1-p)*(h1-h0)^2
  deriv=des-colSums(X*(w*vv*h)); hcor=as.vector(X%*%solve(info,deriv))
  v0=mean((q1-q0-t)^2)+sum(w*vv*(h^2+v_h))
  vtotal=mean((q1-q0-t)^2)+sum(w*vv*((h+hcor)^2+v_h))
  r=sqrt(v0/vtotal)
  b=function(v) {
   gt=pmax(.025,v);gc=pmax(.025,1-v)
   c(B1=mean(vv[1:n]*(1-prob/gt)/gt),B0=mean(vv[n+1:n]*(1-(1-prob)/gc)/gc))
  }
  c(rank=qr(info)$rank,condition=kappa(info,exact=TRUE),r=r,cov=2*pnorm(1.96*r)-1,naive=v0,corrected=vtotal,covtwice=2*sum(w*vv*h*hcor),extra=sum(w*vv*hcor^2), (1-p)*b(gs)+p*b(gm))
}
p=1-(1-1/n)^(4*n/5)
ach=mean(r$g_observed_arm_mean[r$design=="ST" & r$arm=="B"])
pr=function(x)mean(ifelse(A,clip(x,.001),1-clip(x,.001)))
k=uniroot(function(k)(1-p)*pr(ps)+p*pr((1-k)*ps+k*A)-ach,0:1,tol=1e-13)$root
gt=clip(ps,.05)
gh=plogis(glm.fit(cbind(1,g$Z),gt,family=quasibinomial())$linear.predictors)

score <- function(D,y,w=1) max(abs(crossprod(D,w*y)))/n
stopifnot(score(cbind(1,g$Z),gt-gh)<1e-7)
mixg=clip((1-k)*ps+k*A,.001)
V=rbind(recorded_logistic=pred(bd=.01),recorded_exact=pred(gs=A),
        recorded_mixture=pred(gm=mixg,p=p), recorded_smooth=pred(),
        generated_true=pred(prob=gt,gs=gt),generated_logistic=pred(prob=gt,gs=gh,bd=.01))
stopifnot(max(abs(V[,"corrected"]-V[,"naive"]-V[,"covtwice"]-V[,"extra"]))<1e-10)
save_table(V,"variance")
risk <- function(g0) {
 g0=clip(g0,.001)
 u=ifelse(A,g0,1-g0)
 c(received=mean(u),brier=mean((1-u)^2),logloss=-mean(log(u)),extreme=mean(g0<.025|g0>.975))
}
M=rbind(smooth=c(lambda=0,risk(ps)),mixture=c(lambda=k,(1-p)*risk(ps)+p*risk(mixg)))
stopifnot(abs(M[2,"received"]-ach)<1e-10)
save_table(M,"mixture")
g <- build_cell_generator(list(outcome="wrong",eta=1,coarsen_K=Inf),ob$data,ob$vars)
q0 <- plogis(g$lp(0,iq)); q1 <- plogis(g$lp(1,iq)); t=mean(q1-q0)
q=c(q1,q0)
nonlinear=function(pi) {
 xp=cbind(1,g$Z)
 pg=glm.fit(xp,pi,family=quasibinomial())$fitted.values
 pp=clip(pg,.01)
 w=c(pi,1-pi)
 qb=glm.fit(X[w>0,],q[w>0],weights=w[w>0],family=quasibinomial())$coefficients
 qh=plogis(X%*%qb);h1=qh[iq];h0=qh[n+iq]
 wt=pi/pp;wc=(1-pi)/(1-pp)
 stopifnot(score(X,q-qh,w)<1e-7,score(xp,pi-pg)<1e-7)
 c(truth=t,qscore=score(X,q-qh,w),gscore=score(xp,pi-pg),
   gcomp=mean(h1-h0)-t,ipw=weighted.mean(q1,wt)-weighted.mean(q0,wc)-t,
   aipw=mean((1-wt)*(h1-q1)-(1-wc)*(h0-q0)))
}
save_table(rbind(ST=nonlinear(A),GT=nonlinear(gt)),"nonlinear")
cat("Verified rank, expected scores, variance identity and mixture calibration.\n")
