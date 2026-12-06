# SPDX-License-Identifier: GPL-3.0-or-later
# SALVATION S0: fresh public fit benchmark, no sealed scientific reruns.
args <- commandArgs(TRUE)
stopifnot(length(args)==5L)
route <- args[1]; case <- args[2]; profile <- args[3]; lib <- args[4]; out <- args[5]
stopifnot(route %in% c("A","B","C"), profile %in% c("carrier","corrected"))
.libPaths(c(lib,.libPaths()))
library(INLAvaan)
stopifnot(normalizePath(find.package("INLAvaan"))==normalizePath(file.path(lib,"INLAvaan")))
capture.output(sessionInfo(),file=file.path(out,"session.txt"))
options(inlavaan.backend=if(route=="C")"r" else NULL,inlavaan.force_r_path=route=="C")
dat <- lavaan::HolzingerSwineford1939
mod <- "visual =~ x1+x2+x3\ntextual =~ x4+x5+x6\nspeed =~ x7+x8+x9"
fun <- INLAvaan::acfa
a <- list(model=mod,data=dat,meanstructure=TRUE,std.lv=TRUE,nsamp=1000L,verbose=FALSE,test="none",cores=1L)
if(case=="multigroup") { a$group <- "school"
} else if(case=="fiml") {
  set.seed(60091L)
  for(j in paste0("x",1:9)) dat[sample.int(nrow(dat),20L),j] <- NA_real_
  a$data <- dat; a$missing <- "ML"
} else if(case=="poldem") {
  a$data <- lavaan::PoliticalDemocracy
  a$model <- "ind60 =~ x1+x2+x3\ndem60 =~ y1+y2+y3+y4\ndem65 =~ y5+y6+y7+y8\ndem60 ~ ind60\ndem65 ~ ind60+dem60\ny1 ~~ y5\ny2 ~~ y4+y6\ny3 ~~ y7\ny4 ~~ y8\ny6 ~~ y8"
  a$std.lv <- FALSE; fun <- INLAvaan::asem
} else stopifnot(case %in% c("hs","gcp"))
if(route=="A") {
  a$vb_correction <- if(profile=="carrier") "none" else "onestep"
  a$marginal_method <- if(profile=="carrier") "gaussian" else "skewnorm"
  a$marginal_scan <- if(profile=="carrier") "plain" else "linear"
  a$control <- INLAvaan::inlavaan_control(centring=FALSE,cor_map=if(case=="gcp") "xcpc" else "tanh")
} else {
  a$vb_correction <- profile!="carrier"
  a$marginal_method <- if(profile=="carrier") "marggaus" else "skewnorm"
  a$marginal_correction <- if(profile=="carrier") "none" else "shortcut"
  a$use_gcp <- case=="gcp"
}
# No same-target assertion across generations: check resolved priors/maps and scientific outputs first.
capture.output(dput(a[setdiff(names(a),"data")]),file=file.path(out,"settings.txt"))
write.table(data.frame(n=nrow(a$data),p=ncol(a$data),missing=sum(is.na(a$data))),file.path(out,"input.tsv"),sep="\t",row.names=FALSE)
for(rep in 1:3) {
  set.seed(60000L+rep)
  ws <- character()
  f <- NULL
  err <- NULL
  tm <- system.time(f <- tryCatch(withCallingHandlers(do.call(fun,a),warning=function(w){ws<<-c(ws,conditionMessage(w))}),error=function(e){err<<-conditionMessage(e);NULL}))
  stat <- if(is.null(f)) "FIT_ERROR" else "FIT_RETURNED"
  backend <- if(route=="A") "upstream_R" else "unknown"
  init <- NA_character_
  st <- c(user.self=NA_real_,sys.self=NA_real_,elapsed=NA_real_)
  nd <- NA_integer_; nfinite <- NA_integer_; posterr <- NA_character_
  if(!is.null(f)) {
    int <- f@external$inlavaan_internal
    if(route!="A") {
      backend <- if(is.null(int$native_backend)) "R" else "native"
      init <- as.character(int$init_method)[1]
      if(backend!=(if(route=="B")"native" else "R")) stat <- "ROUTE_MISMATCH"
    }
    # Export exact scientific output and carrier/partable metadata, not closures or raw private data.
    saveRDS(list(partable=int$partable,theta_star=int$theta_star,
      theta_star_novbc=int$theta_star_novbc,Omega=int$Omega,Sigma_theta=int$Sigma_theta,
      approx_data=int$approx_data,mloglik=int$mloglik),file.path(out,paste0("carrier-",rep,".rds")))
    tryCatch(write.table(as.data.frame(INLAvaan::parameterEstimates(f)),file.path(out,paste0("estimates-",rep,".tsv")),sep="\t",row.names=FALSE,quote=TRUE),error=function(e)writeLines(conditionMessage(e),file.path(out,paste0("estimate-error-",rep,".txt"))))
    tryCatch(capture.output(INLAvaan::timing(f),file=file.path(out,paste0("timing-",rep,".txt"))),error=function(e)writeLines(conditionMessage(e),file.path(out,paste0("timing-error-",rep,".txt"))))
    set.seed(61000L+rep)
    dr <- NULL
    st <- system.time(dr <- tryCatch(INLAvaan::sampling(f,type="lavaan",nsamp=1000L,silent=TRUE),error=function(e){posterr<<-conditionMessage(e);NULL}))
    if(!is.null(dr)) {nd<-nrow(dr); nfinite<-sum(is.finite(as.matrix(dr))); saveRDS(dr,file.path(out,paste0("draws-",rep,".rds")))}
    if(stat=="FIT_RETURNED") stat<-if(is.null(dr)||!identical(as.integer(nd),1000L))"POSTFIT_REVIEW" else "EXECUTED_NOT_EQUIVALENCE_CERTIFIED"
  }
  writeLines(c(ws,if(!is.null(err))paste("FIT ERROR:",err),if(!is.na(posterr))paste("POSTFIT ERROR:",posterr)),file.path(out,paste0("conditions-",rep,".txt")))
  rec <- data.frame(route=route,case=case,profile=profile,rep=rep,temperature=if(rep==1)"cold_fit_in_fresh_process" else "warm_fit_same_process",status=stat,backend=backend,init=init,fit_elapsed=unname(tm["elapsed"]),fit_user=unname(tm["user.self"]),fit_sys=unname(tm["sys.self"]),sample_elapsed=unname(st["elapsed"]),sample_user=unname(st["user.self"]),sample_sys=unname(st["sys.self"]),sample_rows=nd,sample_finite=nfinite)
  write.table(rec,file.path(out,paste0("result-",rep,".tsv")),sep="\t",row.names=FALSE,quote=TRUE)
  print(rec)
  if(is.null(f)) break
  rm(f);gc()
}
