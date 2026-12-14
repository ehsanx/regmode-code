# Two scales per design, same geometry across designs. Values next to
# closely spaced marks retain the direction of small changes.
local({
 open_pdf(out("fig_grouped.pdf"),7.05,5.78,9)
 par(mar=rep(0,4),xaxs="i",yaxs="i",family="sans")
 plot.new(); plot.window(xlim=c(0,700),ylim=c(568,0))
 ink="#182E3C"; teal="#006B7B"; red="#A33C18"; faint="#D5DFE2"; grey="#83949B"
 tx=function(x,y,s,adj=.5,size=.97,bold=FALSE,col=ink) text(x,y,s,adj=c(adj,.5),cex=size,font=if(bold) 2 else 1,col=col)
 rule=function(x,x2,y,col=faint) segments(x,y,x2,y,col=col)
 for(j in 0:1){
  tx(269+276*j,15,c("Recorded treatment","Generated treatment")[j+1],bold=TRUE,size=1.14)
  rule(139+276*j,403+276*j,30,ink)
 }
 tx(6,48,"A   What was available in training and how well were held-out rows predicted?",0,1.07,TRUE)
 mark=function(x,y,p) points(x,y,pch=c(21,15)[p],col=c(teal,red)[p],bg="white",cex=.92,lwd=1.5)
 for(j in 0:1){
  base=143+j*276
  mark(base+143,73,1);tx(base+170,73,"Row",size=.88)
  mark(base+205,73,2);tx(base+238,73,"Group",size=.88)
  u=subset(D,design==sets[j+1])[1:4,]
  for(i in 1:4){
   y=97+(i-1)*51
   if(!j) tx(6,y,c("Training copy (%)","Treatment log loss","Outcome log loss","Extreme (%)")[i],0,.94)
   lim=list(c(0,60),c(.25,.60),c(.25,.60),c(0,7))[[i]]
   pos=function(v) base+4+(v-lim[1])/diff(lim)*112
   ticks=pos(lim)
   rule(ticks[1],ticks[2],y+13)
   tx(ticks,y+25,as.character(lim),size=.78)
   values=c(u$B[i],u$C[i])
   segments(pos(values[1]),y-4,pos(values[2]),y+4,col=grey,lwd=1.3)
   mark(pos(values[1]),y-4,1);mark(pos(values[2]),y+4,2)
   tx(base+c(170,238),y,fmt(values,c(2,4,4,2)[i]),size=.94)
  }
 }
 rule(6,686,290,ink)
 tx(6,312,"B   How did reported standard errors compare with the spread of estimates?",0,1.07,TRUE)
 points(14,337,pch=21,cex=1.05,lwd=1.7,bg="white",col=teal)
 tx(27,337,"Root mean square of reported SEs",0,.95)
 segments(277,330,277,344,col=red,lwd=2.5);tx(289,337,"Empirical SD of estimates",0,.95)
 tx(6,370,"Method and folds",0,.92,TRUE)
 for(j in 0:1){
  base=143+276*j
  tx(base+67,370,"Risk percentage points",size=.9,bold=TRUE)
  tx(base+173,370,"Ratio",size=.9,bold=TRUE)
  tx(base+238,370,"Bias (pp)",size=.9,bold=TRUE)
  x=function(v) base+5+v*42
  segments(x(0:3),386,x(0:3),534,col=faint)
  tx(x(0:3),549,0:3,size=.87)
  for(i in 1:4){
   k=methods[ceiling(i/2)]; a=c("B","C")[2-i%%2]
   u=pf[pf$design==sets[j+1]&pf$arm==a&pf$estimator==k,]
   y=c(404,440,482,518)[i]
   if(!j){
    if(i%%2) tx(6,y,toupper(k),0,.92,TRUE)
    tx(66,y,if(a=="B") "Row" else "Group",0,.92)
   }
   x0=x(100*u$rms_se); x1=x(100*u$emp_sd)
   segments(x0,y,x1,y,col=grey,lwd=2)
   points(x0,y,pch=21,cex=1.05,lwd=1.7,bg="white",col=teal)
   segments(x1,y-7,x1,y+7,col=red,lwd=2.5)
   tx(base+173,y,fmt(u$se_ratio,3));tx(base+238,y,sg(100*u$bias,3))
  }
 }
 rule(6,686,461)
 dev.off()
})
# Coverage at all closed endpoints, including exact maxima. No grid approximation.
local({
 open_pdf(out("fig_group_peaks.pdf"),6.7,3.2,9)
 par(mfrow=c(1,2),mar=c(3.4,3.7,1.8,.8),mgp=c(2,.55,0),tcl=-.25)
 for(k in methods){
   plot(0,0,type="n",xlim=c(.045,.22),ylim=c(0,100),xlab="Common target (risk difference)",
        ylab="Coverage (%)",main=toupper(k),las=1,bty="l")
   abline(h=95,v=TRUTH,lty=3,col="grey45")
   cols=c("#954226","#006B7B")
   for(j in 1:2){
    v=getfit("ST",c("B","C")[j])
    lo=est(v,k)-1.96*se(v,k); hi=est(v,k)+1.96*se(v,k)
    pos=sort(unique(c(lo,hi)))
    before=vapply(pos,function(u)sum(lo<u & u<=hi),integer(1))
    at=vapply(pos,function(u)sum(lo<=u & u<=hi),integer(1))
    after=vapply(pos,function(u)sum(lo<=u & u<hi),integer(1))
    lines(rep(pos,each=3),as.vector(rbind(before,at,after))/5,lty=j,lwd=1.5,col=cols[j])
    points(pos[which.max(at)],max(at)/5,pch=16,cex=.75,col=cols[j])
   }
   legend("topright",c("B","C"),col=cols,lty=1:2,lwd=1.5,bty="n",cex=1.02)
 }
 dev.off()
})

# Use distinguishable symbols and line styles even in black and white.
local({
 open_pdf(out("fig_floor.pdf"),6.65,2.62,9)
 par(mfrow=c(1,2),mar=c(3,3.8,1.6,.6),mgp=c(1.85,.52,0),tcl=-.23,las=1)
 labs <- fmt(cl$floor,2)
 plot(1:6,100*cl$rows_touched,type="b",pch=16,bty="l",xaxt="n",
      xlab="Design floor",ylab="Profiles moved (%)",main="Change to assignment",col="#075569")
 axis(1,1:6,labs)
 plot(1:6,100*cl$limit_bias_ipw,type="b",pch=1,lty=2,bty="l",xaxt="n",
      ylim=c(-.16,.62),xlab="Design floor",ylab="IPW bias (risk pp)",main="Additive outcome")
 axis(1,1:6,labs)
 abline(h=0,col="grey75")
 with(ip,{
   segments(2:6,100*(archived_bias-1.96*archived_mcse),2:6,100*(archived_bias+1.96*archived_mcse),col="#075569")
   points(2:6,100*archived_bias,pch=15,col="#075569")
 })
 legend("topleft",c("Limit","Archive"),pch=c(1,15),lty=c(2,NA),col=c("black","#075569"),bty="n",cex=.88)
 dev.off()
})
