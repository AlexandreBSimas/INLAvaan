# Fresh ordinary public fit benchmark, adapted from pinned v60 worker.
# Only public lavaan data; no old campaigns, no MCMC.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==7L)
case <- args[1]; route <- args[2]; reps <- as.integer(args[3])
lib <- args[4]; out <- args[5]; profile <- args[6]; batch <- as.integer(args[7])
stopifnot(profile %in% c('carrier','corrected'),batch>=1L)
.libPaths(c(lib,.libPaths()))
library(INLAvaan)
stopifnot(normalizePath(find.package("INLAvaan")) ==
            normalizePath(file.path(lib,"INLAvaan")))
options(digits=17)
capture.output(sessionInfo(), file=file.path(out,"session.txt"))
old <- route %in% c("rcpp","historical_r")
options(inlavaan.backend=if(route=="historical_r") "r" else NULL,
        inlavaan.force_r_path=route=="historical_r",
        inlavaan.legacy_lisrel=route=="transition",
        inlavaan.shared_lisrel=route=="shared",
        inlavaan.native_path=FALSE,inlavaan.native_curvature=FALSE,
        inlavaan.native_taylor=FALSE)
dat <- lavaan::HolzingerSwineford1939
mod <- "visual =~ x1+x2+x3
textual =~ x4+x5+x6
speed =~ x7+x8+x9"
fun <- INLAvaan::acfa
args0 <- list(model=mod,data=dat,meanstructure=TRUE,std.lv=TRUE,
              nsamp=1000L,verbose=FALSE,test="none",cores=1L,
              dp=INLAvaan::priors_for(nu="normal(0,32)",alpha="normal(0,10)",
                   lambda="normal(0,10)",beta="normal(0,10)",
                   theta="gamma(1,.5)[sd]",psi="gamma(1,.5)[sd]",rho="beta(1,1)"))
if(case=="poldem") {
  args0$data <- lavaan::PoliticalDemocracy
  args0$model <- "ind60 =~ x1+x2+x3
dem60 =~ y1+y2+y3+y4
dem65 =~ y5+y6+y7+y8
dem60 ~ ind60
dem65 ~ ind60+dem60
y1 ~~ y5
y2 ~~ y4+y6
y3 ~~ y7
y4 ~~ y8
y6 ~~ y8"
  args0$std.lv <- FALSE
  fun <- INLAvaan::asem
} else if(case=="multigroup") {
  args0$group <- "school"
} else if(case=="fiml") {
  set.seed(60091L)
  for(j in paste0("x",1:9)) dat[sample.int(nrow(dat),20L),j] <- NA_real_
  args0$data <- dat; args0$missing <- "ML"
} else if(case=="hs_nomean") {
  args0$meanstructure <- FALSE
} else stopifnot(case %in% c("hs","gcp"))
if (case=="gcp" && !old) {
  writeLines("INCOMPATIBLE: historical use_gcp chart is not the modern public contract",
             file.path(out,"incompatible.txt"))
  quit(status=0L)
}
if(old) {
  args0$vb_correction <- profile=="corrected"
  args0$marginal_method <- if(profile=="corrected") "skewnorm" else "marggaus"
  args0$marginal_correction <- if(profile=="corrected") "shortcut" else "none"
  args0$use_gcp <- case=="gcp"
} else {
  args0$vb_correction <- if(profile=="corrected") "onestep" else "none"
  args0$marginal_method <- if(profile=="corrected") "skewnorm" else "gaussian"
  args0$marginal_scan <- if(profile=="corrected") "linear" else "plain"
  args0$control <- list(centring=FALSE)
  args0$silent <- TRUE
}
saveRDS(args0,file.path(out,"settings.rds"))
ns <- asNamespace("INLAvaan")
getf <- function(n) get(n,envir=ns,inherits=FALSE)
probe_file <- file.path(dirname(dirname(out)),"probes.rds")
# A fit-return receipt is written before any post-fit scientific checks.
# Alternate order is controlled by the driver; seeds match across routes.
for(rep in seq_len(reps)) {
  dest <- file.path(out,sprintf("rep-%02d",rep)); dir.create(dest)
  outcome <- tryCatch({
    set.seed(60000L+10L*batch+rep)
    tm <- system.time(f <- do.call(fun,args0))
    write.table(data.frame(case=case,route=route,profile=profile,batch=batch,rep=rep,elapsed=unname(tm["elapsed"]),user=unname(tm["user.self"]),sys=unname(tm["sys.self"])),file.path(dest,"fit-return.tsv"),sep="\t",row.names=FALSE)
    a <- f@external$inlavaan_internal
    route_label <- if(old) {
      if(is.null(a$native_backend)) "historical_r" else "rcpp"
    } else if(isTRUE(a$engine$legacy_lisrel$shared_core_physical_evaluator)) "shared" else if(!is.null(a$engine$legacy_lisrel)) "transition" else "r_engine"
    expected <- if(route %in% c("upstream","current_r")) "r_engine" else route
    stopifnot(identical(route_label,expected))
    if(route %in% c("transition","shared")) {
      p <- a$engine$legacy_lisrel
      stopifnot(identical(p$foundation_commit,
                    "0cb709fd1e7afb8fa07e9977718beadd6d87a3ed"),
                p$native_calls>0L,p$fallback_calls==0L,
                p$reference_checks>=4L,!p$shared_core_fit,!p$native_optimizer_replaced)
      stopifnot(identical(isTRUE(p$shared_core_physical_evaluator),route=="shared"))
      dput(p,file=file.path(dest,"route.R"))
    }
    mode <- as.numeric(a$theta_star_novbc)
    S <- if(old) a$Sigma_theta else a$Omega
    pt <- a$partable
    key <- as.character(pt$names[pt$free>0 & !duplicated(pt$free)])
    stopifnot(length(key)==length(mode),!anyDuplicated(key),
              all(dim(S)==length(mode)),all(is.finite(c(mode,S,a$mloglik))),
              all(diag(S)>0))
    invisible(chol((S+t(S))/2))
    write.table(data.frame(key=key,mode=mode,sd=sqrt(diag(S))),
                file.path(dest,"mode.tsv"),sep="\t",row.names=FALSE)
    saveRDS(list(key=key,mode=mode,cov=S),file.path(dest,"carrier.rds"))
    if(old) {
      joint <- function(z) c(a$joint_lp(z),a$joint_lp_grad(z))
    } else {
      stopifnot(!anyDuplicated(pt$free[pt$free>0]),length(a$centred)==0L)
      map <- getf("pars_to_x_map")(pt)
      pc <- getf("prepare_priors_for_optim")(pt)
      lm <- a$lavmodel; ss <- a$lavsamplestats; ld <- a$lavdata
      opts <- a$engine$target_provenance$lavoptions
      if(is.null(opts)) {
        # create_lav_from_inlavaan_internal overwrites these public object fields.
        opts <- f@Options
        stopifnot(identical(opts$estimator,"Bayes"),identical(lm@estimator,"ML"))
        opts$estimator <- lm@estimator
        opts$do.fit <- FALSE
        writeLines("restored fit-time ML estimator; original public Bayes options not used",file.path(dest,"options-crosswalk.txt"))
      }
      cache <- a$lavcache
      fiml <- getf("fiml_setup")(lm,ss,ld)
      ml <- getf("multilevel_setup")(lm,ss,ld,cache)
      joint <- function(z) {
        x <- getf("pars_to_x")(z,pt,map)
        ll <- getf("inlav_model_loglik")(x,lm,ss,ld,opts,cache,
                                        fiml=fiml,multilevel=ml)
        gg <- getf("inlav_model_grad")(x,lm,ss,ld,cache,
                                       fiml=fiml,multilevel=ml)
        c(ll+getf("prior_logdens_vectorized")(z,pc,debug=FALSE),
          getf("pars_chain_rule")(gg,z,x,pt,map)+getf("prior_grad_vectorized")(z,pc))
      }
    }
    if(!file.exists(probe_file) && route %in% c("rcpp","current_r")) {
      P <- rbind(mode,mode+.05*sqrt(diag(S))*sin(seq_along(mode)),
                 mode-.05*sqrt(diag(S))*cos(seq_along(mode)))
      saveRDS(list(key=key,P=P),probe_file)
    }
    if(file.exists(probe_file)) {
      ref <- readRDS(probe_file)
      if(setequal(ref$key,key)) {
        m <- match(key,ref$key); back <- match(ref$key,key)
        V <- t(apply(ref$P[,m,drop=FALSE],1,function(z) {
          j <- joint(z); c(j[1],j[-1][back])
        }))
        stopifnot(all(is.finite(V)),all(V[,1]>-1e39))
        colnames(V) <- c("logjoint",ref$key)
        write.table(V,file.path(dest,"probes.tsv"),sep="\t",row.names=FALSE)
      } else writeLines("parameter key mismatch",file.path(dest,"probe-mismatch.txt"))
    }
    at_mode <- joint(mode)
    stopifnot(all(is.finite(at_mode)),at_mode[1]>-1e39)
    if(!old) stopifnot(abs(at_mode[1]-a$engine$lp_max)<=1e-7*max(1,abs(at_mode[1])))
    writeLines(format(at_mode[1],digits=17),file.path(dest,"mode-logjoint.txt"))
    set.seed(61000L+10L*batch+rep)
    sm <- system.time(draws <- INLAvaan::sampling(f,type="lavaan",nsamp=1000L,silent=TRUE))
    stopifnot(nrow(draws)==1000L,all(is.finite(draws)))
    dq <- t(apply(draws,2,function(z) c(mean=mean(z),sd=sd(z),
                                    quantile(z,c(.025,.5,.975),names=FALSE))))
    write.table(data.frame(key=colnames(draws),dq),
                file.path(dest,"draw-summary.tsv"),sep="\t",row.names=FALSE)
    pe <- if(old) lavaan::parameterEstimates(f) else INLAvaan::parameterEstimates(f)
    stopifnot(is.data.frame(pe),nrow(pe)>0L)
    write.table(pe,file.path(dest,"estimates.tsv"),sep="\t",row.names=FALSE)
    capture.output(summary(f),file=file.path(dest,"summary.txt"))
    capture.output(try(INLAvaan::diagnostics(f),silent=TRUE),
                   file=file.path(dest,"diagnostics.txt"))
    capture.output(try(INLAvaan::timing(f,what="all"),silent=TRUE),
                   file=file.path(dest,"stage-timing.txt"))
    dput(a$timing,file=file.path(dest,"stage-timing.R"))
    write.table(data.frame(case=case,route=route,profile=profile,batch=batch,executed=route_label,
      repetition=rep,phase=if(rep==1L)"cold_fit" else "warm_fit",
      seconds=unname(tm["elapsed"]),fit_user=unname(tm["user.self"]),fit_sys=unname(tm["sys.self"]),extraction_seconds=unname(sm["elapsed"]),sample_user=unname(sm["user.self"]),sample_sys=unname(sm["sys.self"]),
      total_seconds=unname(tm["elapsed"]+sm["elapsed"]),q=length(mode),draws=nrow(draws),
      evidence=a$mloglik,stationarity=max(abs(at_mode[-1])*sqrt(diag(S)))),
      file.path(dest,"timing.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
    # Exact native descriptor and same-point comparison on every first carrier
    # batch per model/route; private workflow artifact, public datasets.
    if(batch==1L && rep==1L && profile=="carrier" && route %in% c("rcpp","transition","shared")) {
      if(old) {
        d <- a$native_backend
        x <- getf("pars_to_x")(mode,pt)
        score <- getf("cpp_lisrel_loglik_and_grad")(d,as.numeric(x))
        mu <- getf("cpp_lisrel_implied_mean")(d,as.numeric(x))
        cov <- getf("cpp_lisrel_implied_cov")(d,as.numeric(x))
        payload <- list(descriptor=d,key=key,theta=mode,x=as.numeric(x),score=score,mean=mu,cov=cov,
                        fit_prior=a$joint_lp(mode)-score$loglik,partable=pt)
      } else {
        x <- getf("pars_to_x")(mode,pt,map)
        kernel_ss <- if(case=="hs_nomean") getf("marginalised_samplestats")(ss) else ss
        d <- getf("legacy_lisrel_extract_components")(lm,kernel_ss,ld,x)
        score <- .Call(getf("ivc_legacy_lisrel_score"),d,as.numeric(x))
        tgt <- .Call(getf("ivc_shared_lisrel_create"),d)
        shared <- .Call(getf("ivc_shared_lisrel_eval"),tgt,as.numeric(x))
        stopifnot(shared$status==0L,abs(score$loglik-shared$loglik)<=1e-9*max(1,abs(score$loglik)),
                  max(abs(score$grad-shared$grad)/pmax(1,abs(score$grad)))<=1e-6)
        moments <- lavaan::lav_model_implied(lavaan::lav_model_set_parameters(lm,x))
        for(g in seq_along(shared$moments)){
          stopifnot(max(abs(shared$moments[[g]]$cov-moments$cov[[g]]))<1e-8)
          if(isTRUE(lm@meanstructure))stopifnot(max(abs(shared$moments[[g]]$mean-moments$mean[[g]]))<1e-8)
        }
        # Restricted actual ML: choose a single loading, leave all other
        # physical owners fixed. Compare with R optimize on the old fused body.
        idx <- which(pt$op[pt$free>0]=="=~")[1L]
        ml_result <- tryCatch({
          tt <- system.time(ml <- .Call(getf("ivc_shared_lisrel_fit"),tgt,as.numeric(x),as.integer(idx)))
          xm <- ml$output[1+seq_along(x)]
          ss0 <- getf("ivc_legacy_lisrel_score")
          ll0 <- .Call(ss0,d,xm)
          stopifnot(abs(ll0$loglik-ml$output[1])<=1e-8,abs(ll0$grad[idx])<=1e-6)
          list(status="PASS",fit=ml,elapsed=unname(tt["elapsed"]),old_score=ll0$grad[idx])
        },error=function(e)list(status="FAIL",error=conditionMessage(e)))
        dput(ml_result,file=file.path(dest,"physical_ml.R"))
        # Actual old fused Rcpp wrapper vs shared .Call on one target. Includes
        # R bridge and shared moment allocation; separate from full-fit timing.
        times <- vector("list",3)
        for(k in seq_len(3L)) {
          order <- if(k%%2) c("old","shared") else c("shared","old")
          vv <- setNames(numeric(2),order)
          for(which_route in order) vv[which_route] <- system.time(
            for(j in seq_len(500L)) {
              if(which_route=="old") .Call(getf("ivc_legacy_lisrel_score"),d,as.numeric(x))
              else .Call(getf("ivc_shared_lisrel_eval"),tgt,as.numeric(x))
            })["elapsed"]
          times[[k]] <- data.frame(rep=k,old_seconds=vv["old"],shared_seconds=vv["shared"],evaluations=500L)
        }
        write.table(do.call(rbind,times),file.path(dest,"kernel-timing.tsv"),sep="\t",row.names=FALSE)
        payload <- list(descriptor=d,key=key,theta=mode,x=as.numeric(x),score=score,
                        shared=shared,fit_prior=getf("prior_logdens_vectorized")(mode,pc,debug=FALSE),
                        partable=pt,ml=ml_result)
      }
      saveRDS(payload,file.path(dest,"physical-descriptor.rds"),version=3)
      # Portable JSON uses descriptor values/indices verbatim (R indices 1-based).
      jsonlite::write_json(payload[intersect(names(payload),c("descriptor","key","theta","x","score","shared","fit_prior"))],
                           file.path(dest,"physical-descriptor.json"),digits=NA,auto_unbox=TRUE,na="null")
    }
    rm(f,a,draws); gc()
    "PASS"
  },error=function(e) paste("FAIL",conditionMessage(e),sep=": "))
  writeLines(outcome,file.path(dest,"status.txt"))
  cat(case,route,rep,outcome,"\n")
}
