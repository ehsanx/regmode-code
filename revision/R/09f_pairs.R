# Conditional on both intervals returning on the same dataset. No new fits.
acc <- exch <- list()
stopifnot(all(is.finite(z$est_tmle)),all(is.finite(z$est_aipw)),
          all(is.finite(z$se_tmle)),all(is.finite(z$se_aipw)))
for (d in sets) for (k in methods) {
  x <- getfit(d,"B"); y <- getfit(d,"C"); a <- getfit(d,"A")
  stopifnot(identical(x$seed_data,y$seed_data),identical(a$seed_data,x$seed_data))
  ok <- function(v) is.finite(est(v,k)) & is.finite(se(v,k)) & se(v,k)>0
  take <- ok(x) & ok(y)
  ba <- ok(a) & ok(x)
  ref <- 100*(est(x,k)[ba]-est(a,k)[ba])
  x <- x[take,]; y <- y[take,]
  cells <- list(BB=hit(x,k), BC=hit(x,k,y), CB=hit(y,k,x), CC=hit(y,k))
  smaller <- abs(est(y,k)-TRUTH)<abs(est(x,k)-TRUTH)
  gains <- cells$CC & !cells$BB
  shared <- function(v) mean(abs(est(v,k)-TRUTH)<=Z975*sd(est(v,k)))
  acc[[paste(d,k)]] <- data.frame(design=d,estimator=k,n=sum(take),
    larger_se=sum(se(y,k)>se(x,k)),smaller_error=sum(smaller),
    gains=sum(gains),better_gains=sum(gains & smaller),
    width_B_pp=200*Z975*mean(se(x,k)),width_C_pp=200*Z975*mean(se(y,k)),
    shared_B=shared(x),shared_C=shared(y),n_BA=sum(ba),sd_BA_pp=sd(ref))
  for (from in c("BB","BC","CB")) for (to in if(from=="BB") c("BC","CB") else "CC") {
    diff <- as.integer(cells[[to]])-as.integer(cells[[from]])
    exch[[paste(d,k,from,to)]] <- data.frame(design=d,estimator=k,from=from,to=to,
      n=length(diff),gained=sum(diff==1),lost=sum(diff== -1),discordant=sum(diff!=0),
      change_pp=100*mean(diff),mcse_pp=100*sd(diff)/sqrt(length(diff)))
  }
}
Acc <- rbind_all(acc); Xchg <- rbind_all(exch)
stopifnot(nrow(Xchg)==16,all(Acc$n==500),all(Acc$n_BA==500),
          all(is.finite(z$warnings)),all(z$warnings>0))
write_result(Acc,"accuracy")
write_result(Xchg,"exchange")
write_result(data.frame(records=nrow(z),positive=sum(z$warnings>0),minimum=min(z$warnings),
             maximum=max(z$warnings),errors=sum(z$learner_errors)),"messages")
# Keep the older TMLE minus AIPW fields as originally defined. This file
# uses the article's AIPW minus TMLE order and both joint-return denominators.
gaps <- lapply(sets,function(d) {
  difference <- function(a) {
    v <- getfit(d,a)
    100*(hit(v,"aipw")-hit(v,"tmle"))
  }
  B <- difference("B"); C <- difference("C")
  data.frame(design=d,n=sum(is.finite(B+C)),gap_B=mean(B),gap_C=mean(C),
             change=mean(C-B),mcse=sd(C-B)/sqrt(length(B)))
})
write_result(rbind_all(gaps),"gaps")
