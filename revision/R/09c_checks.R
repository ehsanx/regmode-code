# Finite checks of the algebra. No claims about numerical residuals of the archived fits.
local({
  # Opposite assignments, constant errors and one missing-risk error.
  dev <- function(g,d1,d0) mean((1-c(0,1)/g)*d1-(1-c(1,0)/(1-g))*d0)
  stopifnot(abs(dev(.5,.1,.2))<1e-14,abs(dev(c(.025,.975),.1,.2)+.1*(1-1/1.95))<1e-14,
            abs(dev(.5,c(.2,0),0)-.1)<1e-14,abs(dev(c(.025,.975),c(.2,0),0)-.1)<1e-14)
  test <- expand.grid(g=c(0,.01,.025,.5,.975,.99,1),A=0:1,Y=0:1,Q=c(0,.1,.8,1))
  with(test,{
    p <- pmax(.025,pmin(.975,g))
    old <- (A/p-(1-A)/(1-p))*(Y-Q)
    alt <- (A/pmax(.025,g)-(1-A)/pmax(.025,1-g))*(Y-Q)
    n <- length(A); f <- mean(g<.025|g>.975)
    stopifnot(max(abs(old-alt))<=1/39+1e-14,abs(mean(old-alt))<=f/39,
              abs(sd(old)-sd(alt))/sqrt(n)<=sqrt(f/(n-1))/39,
              all(old[g>=.025 & g<=.975]==alt[g>=.025 & g<=.975]))
  })
  with(subset(test,Q>0&Q<1),for(a in 0:1){
    ga <- pmax(.025,if(a) g else 1-g)
    I <- as.numeric(A==a); eps <- if(a) .036 else -.025
    qa <- function(h) plogis(qlogis(Q)+h/ga)
    gap <- mean(qa(eps))-mean(Q+I*(Y-Q)/ga)
    residual <- mean(I*(Y-qa(eps))/ga)
    upd <- function(h) mean((1-I/ga)*(qa(h)-Q))
    slope <- mean((1-I/ga)*Q*(1-Q)/ga)
    remainder <- abs(upd(eps)-eps*slope)
    bound <- eps^2*mean(abs(1-I/ga)/ga^2)/(12*sqrt(3))
    stopifnot(remainder<=bound+1e-12,abs(residual)>1e-4,abs(gap-upd(eps)+residual)<1e-12,
              abs((upd(1e-6)-upd(-1e-6))/2e-6-slope)<1e-7)
  })
})
cat("Checked finite bias, bounds, targeting residual and signed update derivatives.\n")

# Interior, non-separated binomial example with an ordinary unpenalized MLE.
local({
  v <- expand.grid(A=0:1,W=-1:1,i=1:8)
  v$Y <- with(v,as.integer(i<=3+A+W))
  mod <- glm(Y~A+W,family=binomial(),data=v)
  e <- v$Y-fitted(mod)
  correction <- mean((2*v$A-1)*e/.975)
  stopifnot(mod$converged,all(is.finite(coef(mod))),mod$rank==3,
            max(abs(tapply(e,v$A,sum)))<1e-8,abs(correction)<1e-10)
  # Both paths to CC telescope, including the direction of every exchange.
  for(i in seq_len(nrow(Acc))) {
    rr <- Acc[i,]; u <- subset(Xchg,design==rr$design & estimator==rr$estimator)
    h <- subset(H,design==rr$design & estimator==rr$estimator)
    stopifnot(nrow(u)==4L,nrow(h)==1L)
    for(j in seq_len(4)) {
      step <- h[[u$to[j]]]-h[[u$from[j]]]
      stopifnot(abs(step*u$n[j]-u$gained[j]+u$lost[j])<1e-10)
    }
    stopifnot(abs(sum(u$change_pp)-200*(h$CC-h$BB))<1e-10)
  }
})
cat("Checked logistic cancellation, tight Taylor bound and both hybrid paths.\n")
