# All primary coverage contrasts in percentage points. Other measures in native units.
# A "pair" always has the same data seed in both arms.
rbind_all <- function(xs) { y <- do.call(rbind,xs); row.names(y) <- NULL; y }
arm_rows <- function(z,d,a) {
  r <- z[z$design==d & z$arm==a,]
  r[order(r$seed_data),]
}
# Individual intervals for discordance probabilities give a conservative bound
# on a paired difference, even with no observed discordance.
discordance_ci <- function(pos,neg,n,tail=.0125) {
  lo <- function(k) if(k==0) 0 else qbeta(tail,k,n-k+1)
  hi <- function(k) if(k==n) 1 else qbeta(1-tail,k+1,n-k)
  100*c(lo(pos)-hi(neg),hi(pos)-lo(neg))
}
uncertainty <- function(x,scale=1) {
  if(!length(x)) return(c(NA_real_,NA_real_))
  c(mean(x),sd(x)/sqrt(length(x))) * scale
}
ratio <- function(x,s) {
  u <- s^2
  v <- (x-mean(x))^2
  value <- sqrt(mean(u))/sd(x)
  if (length(x)<2 || !is.finite(value) || mean(u)<=0)
    return(list(rho=NA_real_,infl=rep(NA_real_,length(x))))
  list(rho=value,infl=value/2*(u/mean(u)-v/mean(v)))
}
interactions <- function(tab,identity_col) {
  tab <- tab[tab$contrast=="C minus B",]
  rbind_all(lapply(unique(tab[[identity_col]]),function(id) {
    s <- tab[tab[[identity_col]]==id & tab$design=="ST",]
    g <- tab[tab[[identity_col]]==id & tab$design=="GT",]
    stopifnot(nrow(s)==1L,nrow(g)==1L)
    point <- s$difference-g$difference
    se <- sqrt(s$mcse^2+g$mcse^2)
    data.frame(measure=id, ST_pairs=s$n_pairs, GT_pairs=g$n_pairs, ST_minus_GT=point,
               mcse=se, normal_lo=point-1.96*se, normal_hi=point+1.96*se)
  }))
}
summarize_fits <- function(z, archive=ARCH) {
  pv <- cv <- rv <- dv <- diag_mean <- replay <- list()
  diag_keys <- grep("^(heldout_|fold_|training_|g_|q_|weight_|tmle_epsilon|learner_errors|warnings|distinct_patients)",
                    names(z),value=TRUE)
  contrasts <- list(c("C","B"),c("B","A"),c("C","A"))
  for (d in c("ST","GT")) {
    arms <- setNames(lapply(ARMS,function(a) arm_rows(z,d,a)), ARMS)
    a <- arms$A
    b <- archive[match(a$seed_data,archive$seed_data),]
    stopifnot(!anyNA(b$seed_data),all(b$seed_fit==a$seed_fit))
    for (q in c("est_aipw","se_aipw","est_tmle","se_tmle")) {
      ref <- b[[paste0(q,"_cf")]]
      replay[[length(replay)+1L]] <- data.frame(design=d,seed_data=a$seed_data,quantity=q,
                       archived=ref,replayed=a[[q]],abs_difference=abs(a[[q]]-ref),
                       agree_1e8=is.finite(a[[q]]) & abs(a[[q]]-ref)<=1e-8)
    }
    for (nm in ARMS) {
      v <- arms[[nm]]
      for (key in diag_keys) {
        x <- v[[key]][is.finite(v[[key]])]
        u <- uncertainty(x)
        diag_mean[[length(diag_mean)+1L]] <- data.frame(design=d,arm=nm,diagnostic=key,
                                        n=length(x),mean=u[1],mcse=u[2])
      }
      for(k in c("tmle","aipw")) {
        e <- v[[paste0("est_",k)]]; s <- v[[paste0("se_",k)]]
        if(!any(is.finite(e) & is.finite(s))) stop("No returned intervals in ",d," ",nm," ",k)
        p <- perf(e,s,TRUTH)
        pv[[length(pv)+1L]] <- cbind(data.frame(design=d,arm=nm,estimator=k,
                                          n_dropped=length(e)-p$n_cov),as.data.frame(p))
      }
    }
    for (pair in contrasts) {
      x <- arms[[pair[1]]]; y <- arms[[pair[2]]]
      stopifnot(identical(x$seed_data,y$seed_data))
      label <- paste(pair,collapse=" minus ")
      for (key in diag_keys) {
        delta <- x[[key]]-y[[key]]
        delta <- delta[is.finite(delta)]
        u <- uncertainty(delta)
        dv[[length(dv)+1L]] <- data.frame(design=d,diagnostic=key,contrast=label,n_pairs=length(delta),
                   dropped=nrow(x)-length(delta),difference=u[1],mcse=u[2])
      }
      for (k in c("tmle","aipw")) {
        e1 <- x[[paste0("est_",k)]]; e0 <- y[[paste0("est_",k)]]
        s1 <- x[[paste0("se_",k)]]; s0 <- y[[paste0("se_",k)]]
        ok <- is.finite(e1)&is.finite(e0)&is.finite(s1)&is.finite(s0)
        n <- sum(ok)
        if (n<2) stop("Insufficient valid pairs for ",k," ",d," ",label)
        hit1 <- abs(e1[ok]-TRUTH)<=Z975*s1[ok]
        hit0 <- abs(e0[ok]-TRUTH)<=Z975*s0[ok]
        u <- uncertainty(hit1-hit0,100)
        plus <- sum(hit1 & !hit0); minus <- sum(hit0 & !hit1)
        ci <- discordance_ci(plus,minus,n)
        cv[[length(cv)+1L]] <- data.frame(design=d,estimator=k,contrast=label,n_pairs=n,
           dropped=length(ok)-n,first_pct=100*mean(hit1),second_pct=100*mean(hit0),
           first_only=plus,second_only=minus,difference=u[1],mcse=u[2],
           normal_lo=u[1]-1.96*u[2],normal_hi=u[1]+1.96*u[2],
           conservative_lo=ci[1],conservative_hi=ci[2])
        h <- ratio(e1[ok],s1[ok]); l <- ratio(e0[ok],s0[ok])
        rv[[length(rv)+1L]] <- data.frame(design=d,estimator=k,contrast=label,n_pairs=n,
           dropped=length(ok)-n,first=h$rho,second=l$rho,difference=h$rho-l$rho,
           mcse=sd(h$infl-l$infl)/sqrt(n))
      }
    }
  }
  cv <- rbind_all(cv); rv <- rbind_all(rv); dv <- rbind_all(dv)
  interaction <- interactions(cv,"estimator")
  conservative <- function(k) {
    tt <- cv[cv$contrast=="C minus B" & cv$estimator==k,]
    ci <- function(d) {
      w <- tt[tt$design==d,]
      discordance_ci(w$first_only,w$second_only,w$n_pairs,.00625)
    }
    ci("ST") - rev(ci("GT"))
  }
  ci <- vapply(interaction$measure,conservative,c(0,0))
  interaction$conservative_lo <- ci[1,]; interaction$conservative_hi <- ci[2,]
  replay <- rbind_all(replay)
  archive_check <- rbind_all(lapply(split(replay,list(replay$design,replay$quantity)),function(r) {
    a <- r$abs_difference[is.finite(r$abs_difference)]
    data.frame(design=r$design[1],quantity=r$quantity[1],attempted=nrow(r),
               finite=length(a),agree_1e8=sum(r$agree_1e8),
               max_abs_difference=if(length(a)) max(a) else NA_real_)
  }))
  list(performance_by_arm=rbind_all(pv), paired_coverage_contrasts=cv,
       interaction=interaction, paired_ratio_contrasts=rv,ratio_interaction=interactions(rv,"estimator"),
       diagnostics_by_arm=rbind_all(diag_mean),paired_diagnostics=dv,
       diagnostic_interactions=interactions(dv,"diagnostic"),
       armA_vs_archive=archive_check,armA_by_seed=replay)
}
