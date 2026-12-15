# Sourced by 10_numbers.R. Keep all unrounded input rows traceable in numbers.csv.
gread <- function(key) rd(opt$out,paste0("group_",key,".csv"))
add_group <- function(name,key,data,where,field,scale=1,j=1){
 index <- which(where)
 stopifnot(length(index)==1)
 value <- sprintf(paste0("%.",j,"f"),scale*data[[field]][index])
 def(paste0("gf",name),sub("^-","\\\\ensuremath{-}",value),paste0("group_",key,".csv"),
     paste("data row",index,field,"times",scale))
}
U <- gread("performance_by_arm"); Hy <- gread("hybrid"); Pe <- gread("peaks")
Co <- gread("paired_coverage_contrasts")
for(ds in c("ST","GT")) for(k in c("tmle","aipw")){
 stem <- paste0(if(ds=="ST") "R" else "G",if(k=="tmle") "T" else "A")
 for(a in c("A","B","C")){
  sel=U$design==ds & U$estimator==k & U$arm==a
  for(field in c("coverage","rms_se","emp_sd","bias","se_ratio","rmse","miss_above","miss_below")){
   count=startsWith(field,"miss")
   add_group(paste0(stem,a,gsub("_","",field)),"performance_by_arm",U,sel,field,
       if(count||field=="se_ratio") 1 else 100,if(count) 0 else if(field=="coverage") 1 else 3)
  }
 }
 for(j in c("BC","CB","insample")) add_group(paste0(stem,j),"hybrid",Hy,Hy$design==ds & Hy$estimator==k,j,100)
 for(j in c("first_only","second_only","difference","mcse"))
   add_group(paste0(stem,gsub("_","",j)),"paired_coverage_contrasts",Co,Co$design==ds & Co$estimator==k &
             Co$contrast=="C minus B",j,1,if(j=="mcse") 2 else if(j=="difference") 1 else 0)
}
for(j in 1:6) for(field in c("peak","upper"))
 add_group(paste0(toupper(substr(Pe$estimator[j],1,1)),Pe$arm[j],field),"peaks",Pe,seq_len(6)==j,field,100)
Di <- gread("prediction")
for(j in 1:2) {
 idx=Di$design==c("ST","GT")[j]
 for(m in c("copy","treatment","outcome","tail"))for(v in c("B","C","change","mcse"))
   add_group(paste0(c("R","G")[j],m,v),"prediction",Di,idx & Di$diagnostic==m,v,1,
             if(m=="copy") 1 else if(m=="tail") 2 else if(v %in% c("B","C")) 4 else 5)
}
Ee <- gread("bounds")
for(j in 2:3) for(m in c("low","high")) {
 def(paste0("gf",Ee$arm[j],m),f((Ee[[m]][j]-Ee$tmle[j])/5,1),"group_bounds.csv",
     paste("recorded",Ee$arm[j],m,"minus TMLE count, divided by 5"))
}
def("gfReduction",f((Ee$aipw[2]-Ee$low[2])/5,1),"group_bounds.csv","B AIPW minus guaranteed count / 5")
def("gfContraction",f((Ee$low[2]-Ee$tmle[2]-Ee$high[3]+Ee$tmle[3])/5,1),"group_bounds.csv","B lower gap minus C upper gap")
def("gfBestGain",f(100*(Pe$peak[2]-Pe$coverage[2]),1),"group_peaks.csv","TMLE common row-wise peak minus chosen coverage")
def("gfTarget",f(100*TR$truth_recomputed[1],2),"design/design_truths.csv","first additive target times 100")

# Monte Carlo limits and contrasts quoted in the text.
It <- gread("interaction"); Pr <- gread("paired"); Bt <- gread("boot")
Ft <- gread("fits")
for (k in c("tmle","aipw")) {
  ab <- toupper(substr(k,1,1))
  add_group(paste0(ab,"Interaction"),"interaction",It,It$measure==k,"ST_minus_GT")
  w <- U$design=="ST" & U$estimator==k & U$arm=="C"
  n <- U$n_cov[w]; hits <- n-U$miss_above[w]-U$miss_below[w]
  ci <- binom.test(hits,n)$conf.int
  for (q in 1:2) def(paste0("gf",ab,c("Lower","Upper")[q]),f(100*ci[q],1),
                    "group_performance_by_arm.csv",paste("data row",which(w),"exact binomial 95% limit",q))
}
for (j in c("lower","upper","change")) add_group(paste0("Boot",j),"boot",Bt,
   Bt$design=="ST" & Bt$estimator=="aipw" & Bt$measure=="RMSE",j,1,3)
for (j in c("diff","mcse")) add_group(paste0("Gap",j),"paired",Pr,Pr$design=="ST",j,1,if(j=="diff") 1 else 2)
for (a in c("B","C")) {
  w <- Ft$arm==a & Ft$design=="ST"
  add_group(paste0(a,"Spread"),"fits",Ft,w,"sd",1,2)
  add_group(paste0(a,"Gap"),"fits",Ft,w,"diff",-1,1)
  for (k in c("tmle","aipw")) {
    w2 <- U$arm==a & U$estimator==k
    def(paste0("gf",a,toupper(substr(k,1,1)),"Rules"),
        f(100*(U$coverage[w2 & U$design=="GT"]-U$coverage[w2 & U$design=="ST"]),1),
        "group_performance_by_arm.csv",paste(a,k,"GT minus ST coverage times 100"))
  }
}
w <- Di$diagnostic=="treatment"
def("gfLossContrast",f(Di$change[w & Di$design=="ST"]-Di$change[w & Di$design=="GT"],5),
    "group_prediction.csv","treatment change ST minus GT")
def("gfLossError",f(sqrt(sum(Di$mcse[w]^2)),5),"group_prediction.csv","treatment change MCSE by quadrature")
add_group("TBshared","peaks",Pe,Pe$estimator=="tmle" & Pe$arm=="B","shared",100)

Ac <- gread("accuracy"); Ex <- gread("exchange"); Ri <- gread("ratio_interaction")
for (k in c("tmle","aipw")) {
  ab <- toupper(substr(k,1,1))
  add_group(paste0(ab,"MC"),"interaction",It,It$measure==k,"mcse",1,2)
  for (field in c("ST_minus_GT","mcse"))
    add_group(paste0(ab,"Ratio",if(field=="mcse") "MC" else "Diff"),
              "ratio_interaction",Ri,Ri$measure==k,field,1,3)
  for (ds in c("ST","GT")) {
    st <- paste0(if(ds=="ST") "R" else "G",ab)
    for (field in c("n","larger_se","smaller_error","better_gains","gains","sd_BA_pp",
                    "width_B_pp","width_C_pp","shared_B","shared_C")) {
      shared <- startsWith(field,"shared")
      add_group(paste0(st,gsub("_","",field)),"accuracy",Ac,Ac$design==ds & Ac$estimator==k,
                field,if(shared) 100 else 1,
                if(shared) 1 else if(startsWith(field,"width")) 3 else if(field=="sd_BA_pp") 2 else 0)
    }
  }
}
for (v in c("gained","lost","discordant")) add_group(paste0("Swap",v),"exchange",Ex,
 Ex$design=="ST" & Ex$estimator=="aipw" & Ex$from=="BC" & Ex$to=="CC",v,1,0)
for (j in c("first_only","second_only","difference"))
  add_group(paste0("Ref",gsub("_","",j)),"paired_coverage_contrasts",Co,
            Co$design=="ST" & Co$estimator=="tmle" & Co$contrast=="B minus A",j,1,if(j=="difference") 1 else 0)
for (ds in c("ST","GT")) {
  key <- if(ds=="ST") "R" else "G"
  for(v in c("B","C")) for(m in c("patients","received","copy","tail","forestG"))
    add_group(paste0(key,m,v,"Text"),"prediction",Di,Di$design==ds & Di$diagnostic==m,v,1,
              switch(m,patients=0,received=3,copy=2,tail=3,forestG=1))
  for(m in c("treatment","outcome"))
    add_group(paste0(key,m,"Diff"),"prediction",Di,Di$design==ds & Di$diagnostic==m,"change",1,4)
}
for(j in c("lower","upper","change")) add_group(paste0("TBoot",j),"boot",Bt,
   Bt$design=="ST" & Bt$estimator=="tmle" & Bt$measure=="RMSE",j,1,3)
Wg <- gread("messages")
for (j in names(Wg)) add_group(paste0("Warn",j),"messages",Wg,TRUE,j,1,0)
Vg <- rd(opt$'in',"projection/variance.csv")
for (j in c("naive","corrected","r")) def(paste0("gfExact",j),
 f(Vg[[j]][Vg$scenario=="recorded_exact"],if(j=="r") 3 else 6),"projection/variance.csv",paste("recorded_exact",j))
def("gfSeen",f(1-(1-1/coh_get("n"))^ntr,5),"design/design_cohort.csv","one minus training absence, t=4n/5")
def("gfTruthExact",sprintf("%.17f",TR$truth_recomputed[1]),"design/design_truths.csv","c01 fixed risk difference")
def("gfRefBias",spp(perf_get("c01","aipw","bias"),3),PA,"c01 in-sample parametric AIPW bias in pp")
def("gfRefRatio",f(perf_get("c01","aipw","se_ratio"),3),PA,"c01 in-sample parametric AIPW RMS SE / SD")

weights <- gread("lambda")
def("gfBrierWeight", f(weights$brier, 3), "group_lambda.csv", "weight from Brier scores")
def("gfReceivedWeight", f(weights$received, 3), "group_lambda.csv", "weight from received treatment probabilities")
cal <- gread("calibration")
def("gfReceivedB", f(one(cal$received[cal$label == "Observed B"], "observed B"), 8),
    "group_calibration.csv", "Observed B, mean probability of treatment received")
mix <- rd(opt$'in',"projection/mixture.csv")
def("gfMix",f(mix$lambda[2],4),"projection/mixture.csv","mixture lambda, calibrated to B")
for (method in c("tmle","aipw")) {
  sub <- gread("sensitivity")
  for (field in c("n","diff")) add_group(paste0("NoRank",toupper(substr(method,1,1)),field),
    "sensitivity",sub,sub$estimator==method & sub$design=="ST",field,1,if(field=="n") 0 else 1)
}
for (field in c("n_est","n_cov","coverage")) {
 def(paste0("gfLog",gsub("_","",field)),
     if(field=="coverage") pp(perf_get("c01","aipw",field),1) else perf_get("c01","aipw",field),
     PA,paste("c01 logistic AIPW",field))
}
def("gfCoverSix",pp(perf_get("cf_ST_k006","tmle_cf","coverage"),1),PA,
    "cf_ST_k006 both out-of-fold procedures")
stopifnot(perf_get("cf_ST_k006","tmle_cf","coverage")==perf_get("cf_ST_k006","aipw_cf","coverage"))
