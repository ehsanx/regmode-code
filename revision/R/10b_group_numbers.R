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
