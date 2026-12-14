# Export full-precision data products before rounding for typesetting.
fmt <- function(v,j=1) sprintf(paste0("%.",j,"f"),v)
sg <- function(v,j=1) sprintf(paste0("%+.",j,"f"),v)
pm <- function(x,s,j=1,m=2) paste0(sg(x,j)," (",fmt(s,m),")")
range_text <- function(x,y,j=1) paste(fmt(x,j),"to",fmt(y,j))
dm <- function(x) ifelse(x=="ST","Recorded","Generated")
mkrow <- function(...) paste0(paste(...,sep=" & ")," \\\\")
mid <- "\\midrule"
span <- function(k,title) paste0("\\multicolumn{",k,"}{@{}l}{\\textit{",title,"}} \\\\")
emit <- function(name,layout,lines) {
 lines <- gsub("(?<= )-([0-9.]+)","$-\\1$",lines,perl=TRUE)
 write_lines(c(paste0("\\begin{tabular}{@{}",layout,"@{}}"),"\\toprule",lines,"\\bottomrule","\\end{tabular}"),
             out(paste0("group_",name,".tex")))
}
cv <- S$paired_coverage_contrasts
primary <- subset(cv,contrast=="C minus B")
it <- S$interaction
pf <- S$performance_by_arm
emit("primary","llrrrrr",c(span(7,"A. Coverage within each treatment rule"),
  mkrow("Treatment","Method","B","C","Gained/lost","Change","95\\% MC limits"),
  mkrow("","","(\\%)","(\\%)","(pairs)","pp (MCSE)","(pp)"),mid,
  with(primary,mkrow(dm(design),toupper(estimator),fmt(second_pct),fmt(first_pct),
                     paste(first_only,second_only,sep="/"),pm(difference,mcse),range_text(conservative_lo,conservative_hi))),
  mid,span(7,"B. Difference of changes, recorded minus generated (pp)"),
  with(it,mkrow("",toupper(measure),"","","",pm(ST_minus_GT,mcse),range_text(conservative_lo,conservative_hi)))))
emit("accuracy","llrrrrrr",c(
  mkrow("Treatment","Method","Larger SE","Smaller error","Improved/gains","Width B","Width C","SD widths B/C"),mid,
  with(Acc,mkrow(dm(design),toupper(estimator),larger_se,smaller_error,paste(better_gains,gains,sep="/"),
                 fmt(width_B_pp,3),fmt(width_C_pp,3),paste(fmt(100*shared_B),fmt(100*shared_C),sep="/")))))
exchange <- function(v) with(v,mkrow(dm(design),toupper(estimator),paste(from,"$\\to$",to),
                          gained,lost,discordant,pm(change_pp,mcse_pp)))
for (all_rules in c(FALSE,TRUE)) {
 emit(if(all_rules) "exchanges" else "exchange","lllrrrr",c(
   mkrow("Rule","Method","Switch","Gained","Lost","Changed","pp (MCSE)"),mid,
   exchange(if(all_rules) Xchg else subset(Xchg,design=="ST"))))
}
emit("hybrid","llrrrr",c(mkrow("","", "\\multicolumn{2}{c}{Common row-wise estimate}",
                            "\\multicolumn{2}{c}{Patient-grouped estimate}"),
   "\\cmidrule(lr){3-4}\\cmidrule(l){5-6}",
   mkrow("Treatment","Estimator","Row SE","Group SE","Row SE","Group SE"),mid,
   with(H,mkrow(dm(design),toupper(estimator),fmt(100*BB),fmt(100*BC),fmt(100*CB),fmt(100*CC)))))
emit("all","lllrrrrrrr",c(mkrow("Rule","Fit","Method","Bias","SD","RMS SE","Ratio","RMSE","Cover","Below/above"),mid,
 with(pf,mkrow(dm(design),arm,toupper(estimator),sg(100*bias,3),fmt(100*emp_sd,3),fmt(100*rms_se,3),
          fmt(se_ratio,3),fmt(100*rmse,3),fmt(100*coverage),paste(miss_below,miss_above,sep="/")))))
emit("contrasts","lllrrrl",c(mkrow("Rule","Method","Change","Gained","Lost","pp (MCSE)","95\\% MC limits"),mid,
 with(cv,mkrow(dm(design),toupper(estimator),sub(" minus "," vs ",contrast),first_only,second_only,
                pm(difference,mcse),range_text(conservative_lo,conservative_hi)))))
emit("bootstrap","llrrrrrr",c(mkrow("Rule","Method","SD change","MCSE","95\\% limits","RMSE change","MCSE","95\\% limits"),mid,
 do.call(c,lapply(seq(1,nrow(Tboot),2),function(i){
 u=Tboot[i:(i+1),]; cells=function(j) with(u[j,],mkrow(sg(change,3),fmt(mcse,3),range_text(lower,upper,3)))
 paste(dm(u$design[1]),toupper(u$estimator[1]),sub(" \\\\\\\\$","",cells(1)),cells(2),sep=" & ")}))))
emit("peaks","llrrrrrrr",c(mkrow("Method","Fit","At target","Max. count","Max. \\%","Upper","SD width","Average","Wide"),mid,
 with(P,mkrow(toupper(estimator),arm,fmt(100*coverage),K,fmt(100*peak),fmt(100*upper),fmt(100*shared),fmt(100*area,2),wide))))
emit("bounds","llrrrrrr",c(mkrow("Rule","Fit","TMLE","AIPW","Min. count","Max. count","Min. gap","Max. gap"),mid,
 with(E,mkrow(dm(design),arm,fmt(tmle/5),fmt(aipw/5),low,high,sg((low-tmle)/5),sg((high-tmle)/5)))))
emit("fits","llrrrrrr",c(mkrow("Rule","Fit","Treated","Untreated","$R^2$","SD gap","SD residual","Coverage gap (MCSE)"),mid,
 with(F,mkrow(dm(design),arm,sg(treated,3),sg(untreated,3),fmt(r2,3),fmt(sd,3),fmt(residual,3),pm(-diff,mcse)))))
emit("warnings","llrrrr",c(mkrow("Rule","Fit","Rank","Extreme","Convergence","Learner errors"),mid,
 with(W,mkrow(dm(design),arm,rank,extreme,convergence,0)),mid,
 mkrow("Rule","Method","No rank flag","Covered B","Covered C","pp (MCSE)"),mid,
 with(Rsub,mkrow(dm(design),toupper(estimator),n,B,C,pm(diff,mcse)))))
dig <- function(d,a) {
 x=getfit(d,a)
 cbind(copy=100*x$heldout_rows_with_training_copy_g, treatment=x$g_logloss,outcome=x$q_logloss,
       tail=100*(x$g_share_below_0p025+x$g_share_above_0p975), brier=x$g_brier,received=x$g_observed_arm_mean,
       lower=100*x$g_share_below_0p025,upper=100*x$g_share_above_0p975,forestG=100*x$weight_g_ranger,
       forestQ=100*x$weight_Q_ranger,bart=100*x$weight_g_dbarts,glm=100*x$weight_g_glm,
       patients=x$training_patients_mean,balance=100*x$fold_treated_fraction_range)
}
labs=c("Training copy (\\%)","Treatment log loss","Outcome log loss","Extreme (\\%)","Brier score",
       "Received probability","Below 0.025 (\\%)","Above 0.975 (\\%)","Treatment forest (\\%)","Outcome forest (\\%)",
       "Treatment BART (\\%)","Treatment GLM (\\%)","Training patients","Fold spread (pp)")
D=rbind_all(lapply(sets,function(d){
 u=dig(d,"B"); v=dig(d,"C")
 data.frame(design=d,diagnostic=colnames(u),B=colMeans(u),C=colMeans(v),change=colMeans(v-u),mcse=apply(v-u,2,sd)/sqrt(nrow(u)))
}))
write_result(D,"prediction")
digcols=function(nm){
 x=D[D$design==nm,]
 vapply(seq_along(labs),function(i){
  n=c(2,4,4,3,4,4,4,4,3,3,3,3,1,3)[i]
  paste(fmt(x$B[i],n),fmt(x$C[i],n),pm(x$change[i],x$mcse[i],n,n),sep=" & ")
 },"")
}
emit("prediction","lrrrrrr",c(mkrow("","\\multicolumn{3}{c}{Recorded}","\\multicolumn{3}{c}{Generated}"),
 mkrow("Measure","B","C","Change (MCSE)","B","C","Change (MCSE)"),mid,mkrow(labs,digcols("ST"),digcols("GT"))))
emit("variance","lrrrrr",c(mkrow("Working propensity","Score variance","Twice cov.","Added variance","Total","Ratio"),mid,
 with(V,mkrow(c("Recorded, logistic","Recorded, exact","Recorded, mixture","Recorded, smooth","Generated, true","Generated, logistic"),
              fmt(naive,3),sg(covtwice,3),fmt(extra,3),fmt(corrected,3),fmt(r,3)))))
Agrid=read.csv(out("performance_all.csv"))
nr=rbind_all(lapply(1:2,function(i){
 v=subset(Agrid,cell_id==c("c02","c10")[i] & key %in% c("gcomp","ipw","aipw"))
 data.frame(design=N$scenario[i],method=v$key,n=v$n_est,limit=100*unlist(N[i,v$key]),observed=100*v$bias,
            coverage=100*v$coverage)
}))
stopifnot(nrow(nr)==6,max(abs(nr$limit-nr$observed))<.1)
write_result(nr,"nonlinear")
emit("nonlinear","llrrrr",c(mkrow("Rule","Method","Returned","Limit","Observed","Coverage (\\%)"),mid,
 with(nr,mkrow(dm(design),c(gcomp="G-computation",ipw="IPW",aipw="AIPW")[method],n,sg(limit,3),sg(observed,3),fmt(coverage)))))
mix=data.frame(label=c("Observed B","Mixture","Observed C","Smooth propensity"),
 received=c(mean(b$g_observed_arm_mean),M$received[2],mean(g$g_observed_arm_mean),M$received[1]),
 brier=c(mean(b$g_brier),M$brier[2],mean(g$g_brier),M$brier[1]),
 loss=c(mean(b$g_logloss),M$logloss[2],mean(g$g_logloss),M$logloss[1]),
 extreme=c(D$B[4],100*M$extreme[2],D$C[4],100*M$extreme[1]))
emit("mixture","lrrrr",c(mkrow("Prediction","Received","Brier","Log loss","Extreme (\\%)"),mid,
 with(mix,mkrow(label,fmt(received,4),fmt(brier,4),fmt(loss,4),fmt(extreme,2)))))
write_result(mix,"calibration")
res <- read.csv(out("support_table.csv"))
paired_support <- subset(read.csv(out("support_paired.csv")),design=="ST" & fit=="sl")
stopifnot(all(paired_support$K==res$K),all(paired_support$n_pairs==1000))
emit("resolution","lrrrrrrrr",c(
 mkrow("","Target","Single","Min.","\\multicolumn{2}{c}{Recorded (\\%)}","\\multicolumn{2}{c}{Generated (\\%)}","Gap"),
 mkrow("Profiles","RD","mass","treated","TMLE","AIPW","TMLE","AIPW","pp (MCSE)"),mid,
 with(res,mkrow(ifelse(is.finite(K),K,"Full"),fmt(truth,4),fmt(single_treatment_mass,3),
 fmt(smallest_treated_fraction,3),fmt(100*cov_tmle_sl_ST),fmt(100*cov_aipw_sl_ST),
 fmt(100*cov_tmle_sl_GT),fmt(100*cov_aipw_sl_GT),
 pm(100*(cov_aipw_sl_ST-cov_tmle_sl_ST),100*paired_support$mcse,1,1)))))
cl <- subset(read.csv(out("clipping_table.csv")),outcome=="correct")
tm <- subset(read.csv(out("tmle_bounds.csv")),outcome=="correct" & mech=="GT")
ip <- subset(read.csv(out("ipw_check_comparison.csv")),outcome=="correct")
cols <- lapply(sort(unique(tm$analyst_bound)),function(l) {
 z <- subset(tm,analyst_bound==l)
 stopifnot(all(z$n_cov==1000),all(z$delta==cl$floor[-1]))
 c("--",fmt(100*z$coverage))
})
stopifnot(all(ip$floor==cl$floor[-1]))
ipcell <- function(t,s) paste0(sg(100*t,3)," (",fmt(100*s,3),")")
emit("floor","lrrrrrrr",c(
 mkrow("","\\multicolumn{2}{c}{Profiles}","One-row","IPW","\\multicolumn{3}{c}{TMLE coverage (\\%)}"),
 mkrow("$\\delta$","Raised","Lowered","TV","limit","$\\ell=.01$","$.025$","$.10$"),mid,
 with(cl,mkrow(fmt(floor,2),n_below_floor,n_above_ceiling,fmt(tv_from_unclipped,5),sg(100*limit_bias_ipw,3),
              cols[[1]],cols[[2]],cols[[3]]))))
emit("validation","lrrrrrr",c(
 mkrow("$\\delta$","IPW limit","Archive","$J$","Follow-up","$J$","Large sample"),mid,
 with(ip,mkrow(fmt(floor,2),sg(100*limit_bias,3),ipcell(archived_bias,archived_mcse),
 archived_n,ipcell(new_bias,new_mcse),new_n,ipcell(large_m_bias,large_m_mcse)))))
source(file.path(revision_dir(),"R","09e_group_figure.R"))
