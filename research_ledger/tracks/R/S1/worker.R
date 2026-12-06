# Fresh ordinary public fit benchmark, adapted from pinned v60 worker.
# Only public lavaan data; no old campaigns, no MCMC.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==5L)
case <- args[1]; route <- args[2]; reps <- as.integer(args[3])
lib <- args[4]; out <- args[5]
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
} else stopifnot(case %in% c("hs","gcp"))
if (case=="gcp" && !old) {
  writeLines("INCOMPATIBLE: historical use_gcp chart is not the modern public contract",
             file.path(out,"incompatible.txt"))
  quit(status=0L)
}
if(old) {
  args0$vb_correction <- FALSE
  args0$marginal_method <- "marggaus"
  args0$marginal_correction <- "none"
  args0$use_gcp <- case=="gcp"
} else {
  args0$vb_correction <- "none"
  args0$marginal_method <- "gaussian"
  args0$marginal_scan <- "plain"
  args0$control <- list(centring=FALSE)
  args0$silent <- TRUE
}
saveRDS(args0,file.path(out,"settings.rds"))
ns <- asNamespace("INLAvaan")
getf <- function(n) get(n,envir=ns,inherits=FALSE)
probe_file <- file.path(dirname(out),"probes.rds")
for(rep in seq_len(reps)) {
  dest <- file.path(out,sprintf("rep-%02d",rep)); dir.create(dest)
  outcome <- tryCatch({
    set.seed(60000L+rep)
    tm <- system.time(f <- do.call(fun,args0))
    a <- f@external$inlavaan_internal
    route_label <- if(old) {
      if(is.null(a$native_backend)) "historical_r" else "rcpp"
    } else if(!is.null(a$engine$legacy_lisrel)) "transition" else "r_engine"
    expected <- if(route %in% c("upstream","current_r")) "r_engine" else route
    stopifnot(identical(route_label,expected))
    if(route=="transition") {
      p <- a$engine$legacy_lisrel
      stopifnot(identical(p$foundation_commit,
                    "0cb709fd1e7afb8fa07e9977718beadd6d87a3ed"),
                p$native_calls>0L,p$fallback_calls==0L,
                p$reference_checks>=4L,!p$shared_core_fit,!p$native_optimizer_replaced)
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
      if(is.null(opts)) opts <- f@Options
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
    if(!file.exists(probe_file) && route=="rcpp") {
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
    set.seed(61000L+rep)
    sm <- system.time(draws <- INLAvaan::sampling(f,type="lavaan",nsamp=1000L,silent=TRUE))
    stopifnot(nrow(draws)==1000L,all(is.finite(draws)))
    dq <- t(apply(draws,2,function(z) c(mean=mean(z),sd=sd(z),
                                    quantile(z,c(.025,.5,.975),names=FALSE))))
    write.table(data.frame(key=colnames(draws),dq),
                file.path(dest,"draw-summary.tsv"),sep="\t",row.names=FALSE)
    capture.output(summary(f),file=file.path(dest,"summary.txt"))
    capture.output(try(INLAvaan::diagnostics(f),silent=TRUE),
                   file=file.path(dest,"diagnostics.txt"))
    capture.output(try(INLAvaan::timing(f,what="all"),silent=TRUE),
                   file=file.path(dest,"stage-timing.txt"))
    dput(a$timing,file=file.path(dest,"stage-timing.R"))
    write.table(data.frame(case=case,route=route,executed=route_label,
      repetition=rep,phase=if(rep==1L)"cold_fit" else "warm_fit",
      seconds=unname(tm["elapsed"]),extraction_seconds=unname(sm["elapsed"]),
      total_seconds=unname(tm["elapsed"]+sm["elapsed"]),q=length(mode),draws=nrow(draws),
      evidence=a$mloglik,stationarity=max(abs(at_mode[-1])*sqrt(diag(S)))),
      file.path(dest,"timing.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
    rm(f,a,draws); gc()
    "PASS"
  },error=function(e) paste("FAIL",conditionMessage(e),sep=": "))
  writeLines(outcome,file.path(dest,"status.txt"))
  cat(case,route,rep,outcome,"\n")
}
