# Exact U W1 reference capture, not installed code or a CRAN example.
# Requires central-authorized runner, immutable git archive and isolated install.
# Instrumented reference capture; never use its timings as performance benchmarks.
main<-function(){
  args<-commandArgs(trailingOnly=TRUE)
  stopifnot(length(args)==4L)
  clone<-normalizePath(args[1]);root<-normalizePath(args[2]);lib<-normalizePath(args[3]);out<-args[4]
  pin<-"8fcb845eadd12f62583d49e241dcd39152c3bdf2"
  git<-function(...)system2("git",c("-C",shQuote(clone),...),stdout=TRUE,stderr=TRUE)
  stopifnot(identical(git("rev-parse",paste0(pin,"^{commit}")),pin))
  stopifnot(!file.exists(out));dir.create(out,recursive=TRUE);out<-normalizePath(out)
  .libPaths(c(lib,.libPaths()));library(INLAvaan)
  stopifnot(normalizePath(find.package("INLAvaan"))==normalizePath(file.path(lib,"INLAvaan")))
  ns<-asNamespace("INLAvaan");fn<-function(n)get(n,envir=ns,inherits=FALSE)
  stopifnot(unname(fn("engine_lock")()[["commit"]])=="fff59840ee530f7fbe805af2bde443df8202e585")
  options(digits=17)
  writeLines(c(pin,capture.output(sessionInfo()),capture.output(fn("engine_lock")()),
    "Instrumented source-reference capture, not controlled timing; external seed 13131 per document except original explicit seeds.",
    "Private raw data and fitted objects, redistribution clearance pending."),file.path(out,"provenance.txt"))
  required<-c("lavaan","knitr","lme4","blavaan")
  tidy_available<-requireNamespace("tidyverse",quietly=TRUE)
  writeLines(c("Original README setup includes library(tidyverse).",
    if(tidy_available)"Available: execute original attachment." else "Missing: omit only exact library(tidyverse) expression in README setup; no literal full setup equivalence claimed.",
    "Selected four fit workflows contain no direct tidyverse operation; actual symbol resolution and scientific comparisons remain review."),file.path(out,"setup-deviation.txt"))
  if(!all(vapply(required,requireNamespace,logical(1),quietly=TRUE)))stop("missing original source dependency; no automatic install")
  write.table(data.frame(package=required,version=vapply(required,function(x)as.character(packageVersion(x)),"")),
    file.path(out,"dependencies.tsv"),sep="\t",row.names=FALSE,quote=TRUE)

  # Round-trip finite double representation; separate per-cell statuses distinguish
  # literal strings from missing values. Schema preserves factor levels and types.
  table_out<-function(x,path){
    dir.create(path,recursive=TRUE,showWarnings=FALSE)
    if(is.matrix(x))x<-data.frame(.row_id=if(is.null(rownames(x)))seq_len(nrow(x)) else rownames(x),
       as.data.frame(x,check.names=FALSE),check.names=FALSE)
    else if(is.data.frame(x))x<-data.frame(.row_id=rownames(x),x,check.names=FALSE)
    else x<-data.frame(.index=seq_along(x),.name=if(is.null(names(x)))rep("",length(x)) else names(x),value=unname(x),check.names=FALSE)
    original<-names(x);names(x)<-make.unique(original)
    schema<-data.frame(column=names(x),original=original,type=vapply(x,typeof,""),class=vapply(x,function(z)paste(class(z),collapse=";"),""))
    dat<-status<-vector("list",ncol(x));names(dat)<-names(status)<-names(x)
    for(j in seq_along(x)){
      z<-x[[j]]
      if(!is.atomic(z)||is.complex(z)||is.raw(z))stop("unsupported portable table column")
      flags<-rep("OK",length(z));flags[is.na(z)]<-"NA"
      if(is.numeric(z)){flags[is.nan(z)]<-"NaN";flags[is.infinite(z)&z>0]<-"+Inf";flags[is.infinite(z)&z<0]<-"-Inf"}
      value<-if(is.double(z)&&!inherits(z,c("Date","POSIXt")))sprintf("%.17g",z) else as.character(z)
      value[flags!="OK"]<-""
      dat[[j]]<-value;status[[j]]<-flags
      if(is.factor(z))write.table(data.frame(index=seq_along(levels(z)),level=levels(z)),file.path(path,sprintf("levels-%04d.tsv",j)),sep="\t",row.names=FALSE,quote=TRUE)
    }
    write.table(schema,file.path(path,"schema.tsv"),sep="\t",row.names=FALSE,quote=TRUE)
    write.table(as.data.frame(dat,check.names=FALSE),file.path(path,"values.tsv"),sep="\t",row.names=FALSE,quote=TRUE,na="")
    write.table(as.data.frame(status,check.names=FALSE),file.path(path,"status.tsv"),sep="\t",row.names=FALSE,quote=TRUE)
  }
  portable<-function(x,path,depth=0L){
    dir.create(path,recursive=TRUE,showWarnings=FALSE)
    if(depth>12L){writeLines("depth limit: private evidence only",file.path(path,"omitted.txt"));return(invisible(NULL))}
    if(is.null(x)){writeLines("NULL",file.path(path,"type.txt"));return(invisible(NULL))}
    if(is.function(x)){writeLines(deparse(x),file.path(path,"function-source.txt"));return(invisible(NULL))}
    if(is.environment(x)||isS4(x)||is.language(x)){writeLines(paste("private-only",class(x)),file.path(path,"omitted.txt"));return(invisible(NULL))}
    if(is.array(x)&&length(dim(x))>2L){
      writeLines(paste(dim(x),collapse="\t"),file.path(path,"dimensions.tsv"))
      writeLines("R column-major array",file.path(path,"order.txt"));table_out(as.vector(x),file.path(path,"flat"))
      if(!is.null(dimnames(x)))portable(dimnames(x),file.path(path,"dimnames"),depth+1L)
    }else if(is.matrix(x)||(is.data.frame(x)&&all(vapply(x,is.atomic,logical(1))))||is.atomic(x))table_out(x,path)
    else if(is.list(x)){
      nm<-names(x);if(is.null(nm))nm<-rep("",length(x))
      write.table(data.frame(index=seq_along(x),name=nm),file.path(path,"children.tsv"),sep="\t",row.names=FALSE,quote=TRUE)
      for(j in seq_along(x))portable(x[[j]],file.path(path,sprintf("item-%04d",j)),depth+1L)
    }else writeLines(paste("private-only",class(x)),file.path(path,"omitted.txt"))
    invisible(NULL)
  }

  # Read-only trace of existing engine_call. Copy the actual target bindings
  # before post-fit mutation; do not change statistical target or source.
  cap<-new.env(parent=emptyenv());cap$pending<-list()
  hook<-function(frames){
    found<-Filter(function(fr)all(vapply(c("joint_lp","joint_lp_grad","lavoptions","prior_cache","init","pt"),exists,logical(1),envir=fr,inherits=FALSE)),frames)
    if(length(found)!=1L)stop("cannot uniquely locate fit-time target")
    fr<-found[[1L]]
    needed<-c("ceq.simple","ceq.K","pt","x_map","lavmodel","lavsamplestats","lavdata","lavoptions","lavcache",
      "fiml","multilevel","add_priors","centring","prior_cache")
    target<-new.env(parent=ns)
    for(n in needed)assign(n,get(n,envir=fr,inherits=FALSE),target)
    lp<-get("joint_lp",fr,inherits=FALSE);environment(lp)<-target
    gr<-get("joint_lp_grad",fr,inherits=FALSE);environment(gr)<-target
    settings<-c("init","engine_control","vb_correction","marginal_method","marginal_scan","marginal_laplace_fallback","fp_idx","cores","nsamp","test")
    info<-mget(settings,envir=fr,inherits=FALSE,ifnotfound=list(NULL))
    cap$pending[[length(cap$pending)+1L]]<-list(lp=lp,gr=gr,target=target,settings=info)
  }
  old<-options(inlavaan.r14.reference_hook=hook);on.exit(options(old),add=TRUE)
  trace("engine_call",tracer=quote((getOption("inlavaan.r14.reference_hook"))(sys.frames())),where=ns,print=FALSE)
  on.exit(untrace("engine_call",where=ns),add=TRUE)

  export_fit<-function(fit,path){
    dir.create(path,recursive=TRUE,showWarnings=FALSE)
    i<-get_inlavaan_internal(fit)
    saveRDS(fit,file.path(path,"private-fit.rds"))
    if(length(cap$pending)!=1L)stop("fit-time trace count differs from one; preserve raw fit, review")
    a<-cap$pending[[1L]];cap$pending<-list()
    t<-a$target;theta<-i$theta_star_novbc;nm<-names(a$settings$init)
    stopifnot(length(theta)==length(nm),length(theta)==nrow(i$Omega))
    theta<-setNames(as.numeric(theta),nm)
    dimnames(i$Omega)<-list(nm,nm)
    portable(list(mode=theta,VB_location=setNames(i$theta_star,nm),covariance=i$Omega,
      start=a$settings$init),file.path(path,"working"))
    portable(a$settings,file.path(path,"inference-settings"))
    portable(t$lavoptions,file.path(path,"fit-time-lavaan-options"))
    portable(t$pt,file.path(path,"resolved-partable"))
    portable(t$prior_cache,file.path(path,"resolved-prior-cache"))
    portable(t$x_map,file.path(path,"parameter-map"))
    portable(t$centring,file.path(path,"centring"))
    portable(list(packed=t$ceq.simple,K=t$ceq.K),file.path(path,"equality-packing"))
    writeLines(c(deparse(i$call),"Exact source model syntax captured in original source chunk.",deparse(a$lp),deparse(a$gr)),file.path(path,"target-source.txt"))
    for(g in seq_along(t$lavdata@X)){
      X<-t$lavdata@X[[g]];colnames(X)<-t$lavdata@ov.names[[g]]
      portable(X,file.path(path,sprintf("private-fitted-data-%02d",g)))
      portable(!is.na(X),file.path(path,sprintf("missing-mask-%02d",g)))
    }
    portable(list(nobs=t$lavdata@nobs,ov=t$lavdata@ov.names,group=t$lavdata@group.label),file.path(path,"data-layout"))
    # Actual saved fit evaluator; raw coordinates include centring and equality packing.
    calc<-function(z){
      unpacked<-if(isTRUE(t$ceq.simple))as.numeric(t$ceq.K%*%z) else z
      x<-fn("pars_to_x")(unpacked,t$pt,t$x_map)
      ll<-fn("inlav_model_loglik")(x,t$lavmodel,t$lavsamplestats,t$lavdata,t$lavoptions,t$lavcache,fiml=t$fiml,multilevel=t$multilevel)
      prior<-if(isTRUE(t$add_priors))fn("prior_logdens_vectorized")(fn("centring_prior_pars")(z,x,t$centring),t$prior_cache,debug=FALSE) else 0
      lp<-a$lp(z);score<-a$gr(z)
      list(theta=z,unpacked=unpacked,scientific=x,loglik=ll,raw_prior=prior,joint=lp,
        score=score,status=if(all(is.finite(c(ll,prior,lp,score)))&&ll> -1e39&&lp> -1e39)"FINITE" else "REVIEW")
    }
    delta<-.05*sqrt(diag(i$Omega))*rep(c(1,-1),length.out=length(theta))
    points<-lapply(list(mode=theta,plus=theta+delta,minus=theta-delta,start=a$settings$init),calc)
    portable(points,file.path(path,"target-evaluations"))
    if(points$mode$status!="FINITE"||abs(points$mode$joint-i$engine$lp_max)>1e-8*max(1,abs(i$engine$lp_max)))
      stop("fit-time target reconstruction disagrees with stored mode")
    # Derivative reference by central differences of actual analytic score.
    H<-vapply(seq_along(theta),function(j){
      e<-numeric(length(theta));e[j]<-1e-4*sqrt(i$Omega[j,j])
      -(a$gr(theta+e)-a$gr(theta-e))/(2*e[j])
    },numeric(length(theta)))
    dimnames(H)<-list(nm,nm);portable(H,file.path(path,"negative-Hessian-score-FD"))
    portable(list(summary=i$summary,coefficients=i$coefficients,scientific_covariance=i$vcov_x,
      approximations=i$approx_data,marginals=i$pdf_data,unfitted_summary_draws=i$summary_draws,
      transforms=i$theta_star_trans,derived_undefined=i$def_undefined),file.path(path,"scientific"))
    portable(list(raw_mloglik=i$mloglik,raw_laplace=i$engine$logml_laplace,raw_joint_at_mode=i$engine$lp_max,
      VB=i$vb,normalized_status="REVIEW: not certified normalized; prior support and mean/conditional constants require separate proof"),
      file.path(path,"evidence"))
    portable(list(DIC=i$DIC,PPP=i$ppp,loo=i$loo,waic=i$waic,test=i$test,diagnostics=i$engine$diagnostics,
      scan=i$engine$scan,optimizer=i$opt,counts=i$engine$counts,timing=i$timing,
      engine_timing=i$engine$timing,model_checks=i$model_checks,warnings=i$warnings),file.path(path,"diagnostics"))
    writeLines(c("Captured exact fit source and raw fit, portable working/scientific arrays and original stored diagnostics.",
      "RDS separate private raw evidence. No added joint sampling or normalized evidence claim.",
      "Observed source summary calls only; all later output coverage and statistical equivalence still require central review."),file.path(path,"status.txt"))
  }

  verified<-function(path,sha){
    f<-file.path(root,path)
    stopifnot(identical(git("rev-parse",paste0(pin,":",path)),sha),
      identical(system2("git",c("hash-object",shQuote(f)),stdout=TRUE),sha))
    f
  }
  # Actual exact source fences and external script identities, including hidden shared setup.
  common<-verified("vignettes/_common.R","c06bde46d9b18b549b3b4156f4446b3d84504b27")
  cfa_script<-verified("inst/examples/ex-cfa.R","6a11eb71f9ebf76e7bb1858e0e06b1804aec94be")
  fence<-paste(rep(intToUtf8(96L),3L),collapse="")
  read_chunk<-function(path,sha,first,last){
    src<-verified(path,sha);l<-readLines(src,warn=FALSE)
    stopifnot(startsWith(l[first],fence),trimws(l[last])==fence)
    code<-paste(l[(first+1L):(last-1L)],collapse="\n")
    if(grepl("eval\\s*[:=]\\s*false",paste(l[first],code),ignore.case=TRUE))stop("display-only chunk refused")
    code
  }
  run_chunk<-function(path,sha,first,last,env,external=NULL){
    id<-paste0("WEB-",gsub("[^A-Za-z0-9]+","-",path),"-code_block-",first)
    d<-file.path(out,id);dir.create(d,recursive=TRUE)
    code<-read_chunk(path,sha,first,last)
    writeLines(code,file.path(d,"original-chunk.R"))
    if(!is.null(external)){code<-paste(readLines(external,warn=FALSE),collapse="\n");writeLines(code,file.path(d,"external-script.R"))}
    saveRDS(list(kind=RNGkind(),seed=get0(".Random.seed",envir=.GlobalEnv)),file.path(d,"rng-before.rds"))
    expr<-parse(text=code);conditions<-character();status<-"COMPLETE"
    for(j in seq_along(expr)){
      tag<-sprintf("expr-%04d",j)
      # Only the single explicitly authorized setup attachment may be omitted.
      if(!tidy_available && identical(path,"README.Rmd") && first==9L &&
         identical(expr[[j]],quote(library(tidyverse)))){
        writeLines(c("OMITTED_UNUSED_ATTACHMENT",deparse(expr[[j]]),
          "Original source remains in original-chunk.R; no scientific fit expression changed."),file.path(d,paste0(tag,"-setup-deviation.txt")))
        next
      }
      tryCatch({
        v<-NULL
        log<-capture.output(withCallingHandlers({v<-withVisible(eval(expr[[j]],env));if(v$visible)print(v$value)},
          warning=function(w)conditions<<-c(conditions,paste(tag,"WARNING",conditionMessage(w))),
          message=function(m)conditions<<-c(conditions,paste(tag,"MESSAGE",conditionMessage(m)))))
        writeLines(log,file.path(d,paste0(tag,".txt")))
        if(inherits(v$value,"INLAvaan"))export_fit(v$value,file.path(d,paste0(tag,"-fit")))
        else if(is.data.frame(v$value)||is.matrix(v$value)||is.atomic(v$value))
          portable(v$value,file.path(d,paste0(tag,"-result")))
      },error=function(e){conditions<<-c(conditions,paste(tag,"ERROR",conditionMessage(e)));status<<-"REVIEW"})
      if(status=="REVIEW")break
    }
    writeLines(conditions,file.path(d,"conditions.txt"));writeLines(status,file.path(d,"status.txt"))
    saveRDS(list(kind=RNGkind(),seed=get0(".Random.seed",envir=.GlobalEnv)),file.path(d,"rng-after.rds"))
    if(status!="COMPLETE")stop("source block failed; preserve partial capture")
  }
  cases<-list(cfa=list(path="vignettes/articles/cfa.qmd",sha="ff1a6e93e7db2075dd958bcb8fe851ebee341959",lines=list(c(14,18),c(20,24),c(26,30)),external=26L),
    home=list(path="README.Rmd",sha="35282ecba6632f7247c51fc31858955560b0acd8",lines=list(c(9,27),c(56,92))),
    equality=list(path="vignettes/articles/eqcon.qmd",sha="296d92a059cdedb4c823a13fcfb39f05e0c22528",lines=list(c(14,18),c(20,75))),
    mediation=list(path="vignettes/mediation.qmd",sha="16c24df620b8e2312b77e2e859090291efa31378",lines=list(c(16,20),c(79,93),c(99,114),c(119,122),c(132,134),c(138,152),c(168,171))))
  oldwd<-getwd();on.exit(setwd(oldwd),add=TRUE)
  case_status<-character()
  for(name in names(cases)){
    z<-cases[[name]];env<-new.env(parent=globalenv());set.seed(13131L);cap$pending<-list()
    setwd(dirname(verified(z$path,z$sha)))
    tryCatch({
      for(ln in z$lines)run_chunk(z$path,z$sha,ln[1],ln[2],env,
        if(!is.null(z$external)&&ln[1]==z$external)cfa_script else NULL)
      ds<-switch(name,cfa=lavaan::HolzingerSwineford1939,home=lavaan::PoliticalDemocracy,
        equality=get("dat",env),mediation=get("dat",env))
      portable(ds,file.path(out,paste0("private-original-data-",name)))
      if(name=="equality")portable(lme4::sleepstudy,file.path(out,"private-original-sleepstudy"))
      if(name=="mediation"){
        v<-mget(c("a","b","c","c_lo","c_hi","ab","ab_lo","ab_hi","tot"),env,inherits=FALSE)
        portable(v,file.path(out,"mediation-inline-values"))
      }
      if(length(cap$pending))stop("unassociated fit trace")
      # Record real lookup environments, package search order and namespaces.
      # No claim that all indirect S3 dispatch is equivalent until actual output review.
      symbols<-c("library","source","set.seed","rnorm","data.frame","reshape","names<-","sub","summary","coef","acfa","asem","agrowth","parameterestimates")
      bindings<-lapply(symbols,function(sym){
        val<-get0(sym,envir=env,mode="function",inherits=TRUE)
        data.frame(symbol=sym,found=!is.null(val),environment=if(is.null(val))"" else if(is.primitive(val))"primitive" else environmentName(environment(val)),locations=paste(find(sym,mode="function"),collapse=";"))
      })
      write.table(do.call(rbind,bindings),file.path(out,paste0(name,"-symbol-resolution.tsv")),sep="\t",row.names=FALSE,quote=TRUE)
      writeLines(c("Search path",search(),"Loaded namespaces",sort(loadedNamespaces()),capture.output(sessionInfo())),file.path(out,paste0(name,"-session.txt"))
      case_status[name]<-"COMPLETE_CAPTURE_PENDING_SCIENTIFIC_REVIEW"
    },error=function(e){case_status[name]<<-paste("REVIEW",conditionMessage(e))})
    write.table(data.frame(case=names(case_status),status=unname(case_status)),file.path(out,"case-status.tsv"),sep="\t",row.names=FALSE,quote=TRUE)
  }
  if(!tidy_available){
    omitted<-list.files(out,pattern="-setup-deviation\\.txt$",recursive=TRUE)
    if(length(omitted)!=1L)stop("Expected exactly one omitted setup expression; review")
    writeLines(omitted,file.path(out,"omitted-expression-receipt.txt"))
  }
  if(any(startsWith(case_status,"REVIEW")))quit(status=2L)
}
main()
