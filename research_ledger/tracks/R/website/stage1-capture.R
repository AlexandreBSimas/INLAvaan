# Development-only partial first reference capture, never a Python runtime dependency.
# Exact original source blocks. No MCMC, installs, or public redistribution.
args<-commandArgs(trailingOnly=TRUE)
if(length(args)!=4L||args[4]!="CENTRAL_AUTHORIZATION_REQUIRED")
  stop("upstream clone, verified installed library, fresh private output, central authorization token")
root<-normalizePath(args[1]);lib<-normalizePath(args[2]);out<-args[3]
pin<-"bc4dad12291ed365c68eb87179b10eb858a93b1d"
git<-function(...)system2("git",c("-C",shQuote(root),...),stdout=TRUE,stderr=TRUE)
stopifnot(identical(git("rev-parse","HEAD"),pin),!length(git("status","--porcelain")))
stopifnot(!file.exists(out));dir.create(out,recursive=TRUE)
out<-normalizePath(out);.libPaths(c(lib,.libPaths()))
library(INLAvaan)
stopifnot(normalizePath(find.package("INLAvaan"))==normalizePath(file.path(lib,"INLAvaan")))
ns<-asNamespace("INLAvaan");fn<-function(n)get(n,envir=ns,inherits=FALSE)
stopifnot(unname(fn("engine_lock")()[["commit"]])=="ab03ddc2f707864e8ef8f1dd99190ca877ada91c")
options(digits=17)
writeLines(c(pin,capture.output(sessionInfo()),capture.output(fn("engine_lock")()),
  "PRIVATE reference capture; redistribution review required; installed source receipt must accompany run",
  "External seed 13131 per document because these original source blocks have no seed."),
  file.path(out,"provenance.txt"))
fence<-paste(rep(intToUtf8(96L),3L),collapse="")
chunk<-function(path,sha,first) {
  stopifnot(identical(git("rev-parse",paste0(pin,":",path)),sha))
  lines<-readLines(file.path(root,path),warn=FALSE)
  stopifnot(startsWith(lines[first],fence))
  end<-which(seq_along(lines)>first & trimws(lines)==fence)[1L]
  stopifnot(!is.na(end))
  code<-paste(lines[(first+1L):(end-1L)],collapse="\n")
  if(grepl("eval\\s*[:=]\\s*false",paste(lines[first],code),ignore.case=TRUE))stop("display-only chunk refused")
  code
}
tsv<-function(x,path){
  if(is.matrix(x))x<-data.frame(row_id=if(is.null(rownames(x)))seq_len(nrow(x)) else rownames(x),
      as.data.frame(x,check.names=FALSE),check.names=FALSE)
  else if(is.data.frame(x))x<-data.frame(row_id=rownames(x),x,check.names=FALSE)
  write.table(x,path,sep="\t",row.names=FALSE,na="NA",quote=TRUE)
}
export_fit<-function(fit,dir) {
  dir.create(dir,recursive=TRUE,showWarnings=FALSE)
  i<-get_inlavaan_internal(fit);pt<-i$partable
  saveRDS(fit,file.path(dir,"private-fit.rds"))
  fr<-which(pt$free>0L & !duplicated(pt$free))
  nm<-pt$names[fr];stopifnot(length(nm)==length(i$theta_star_novbc))
  tsv(data.frame(free_id=pt$free[fr],name=nm,mode=i$theta_star_novbc,
                 vb_location=i$theta_star),file.path(dir,"working-mode.tsv"))
  C<-i$Omega;dimnames(C)<-list(nm,nm);tsv(C,file.path(dir,"working-covariance.tsv"))
  if(!is.null(i$vcov_x))tsv(i$vcov_x,file.path(dir,"scientific-covariance.tsv"))
  tsv(i$summary,file.path(dir,"summary.tsv"))
  p<-as.list(pt);n<-length(pt$free)
  keep<-vapply(p,function(x)is.atomic(x)&&length(x)==n,logical(1))
  tsv(as.data.frame(p[keep],check.names=FALSE),file.path(dir,"partable.tsv"))
  if(!is.null(i$approx_data))tsv(i$approx_data,file.path(dir,"approx-data.tsv"))
  if(!is.null(i$pdf_data))for(j in seq_along(i$pdf_data)){
    z<-i$pdf_data[[j]]
    if(is.data.frame(z)&&all(c("x","y")%in%names(z)))
      tsv(data.frame(parameter=names(i$pdf_data)[j],z),file.path(dir,sprintf("density-%04d.tsv",j)))
  }
  if(is.matrix(i$summary_draws))tsv(i$summary_draws,file.path(dir,"saved-summary-draws.tsv"))
  tsv(data.frame(raw_log_evidence_approx=i$mloglik,raw_laplace=i$engine$logml_laplace,
    log_joint_at_mode=i$engine$lp_max,normalized_status="UNRESOLVED unless separate proof"),
    file.path(dir,"evidence.tsv"))
  writeLines(c(capture.output(i$call),capture.output(i$engine$diagnostics),
    capture.output(i$opt),capture.output(i$timing),
    "Saved summary draws are not complete joint samples. No additional sampling performed."),
    file.path(dir,"diagnostics.txt"))
  for(g in seq_along(i$lavdata@X)){
    X<-i$lavdata@X[[g]]
    if(is.matrix(X)){
      colnames(X)<-i$lavdata@ov.names[[g]]
      tsv(X,file.path(dir,sprintf("private-data-group-%d.tsv",g)))
      tsv(!is.na(X),file.path(dir,sprintf("private-mask-group-%d.tsv",g)))
    }
  }
  writeLines("PARTIAL_CAPTURE: score/Hessian, normalized evidence proof, full joint draws, predictive outputs and figure/table data need separate source-matched export.",file.path(dir,"status.txt"))
}
run<-function(id,code,env) {
  d<-file.path(out,id);dir.create(d,recursive=TRUE)
  writeLines(code,file.path(d,"source.R"))
  saveRDS(list(kind=RNGkind(),seed=get0(".Random.seed",envir=.GlobalEnv)),file.path(d,"rng-before.rds"))
  expr<-parse(text=code);logs<-character();status<-"COMPLETE"
  for(j in seq_along(expr)){
    key<-sprintf("expr-%04d",j)
    tryCatch({
      val<-NULL
      log<-capture.output(withCallingHandlers({
        val<-withVisible(eval(expr[[j]],env))
        if(val$visible)print(val$value)
      },warning=function(w){logs<<-c(logs,paste(key,"WARNING",conditionMessage(w)))},
      message=function(m){logs<<-c(logs,paste(key,"MESSAGE",conditionMessage(m)))}))
      writeLines(log,file.path(d,paste0(key,".txt")))
      if(inherits(val$value,"INLAvaan"))export_fit(val$value,file.path(d,paste0(key,"-fit")))
      else if(is.data.frame(val$value)||is.matrix(val$value)){
        saveRDS(val$value,file.path(d,paste0(key,"-private.rds")))
        tsv(val$value,file.path(d,paste0(key,".tsv")))
      }
    },error=function(e){logs<<-c(logs,paste(key,"ERROR",conditionMessage(e)));status<<-"REVIEW"})
    if(status=="REVIEW")break
  }
  writeLines(logs,file.path(d,"conditions.txt"))
  writeLines(status,file.path(d,"status.txt"))
  saveRDS(list(kind=RNGkind(),seed=get0(".Random.seed",envir=.GlobalEnv)),file.path(d,"rng-after.rds"))
  if(status!="COMPLETE")stop("source block failed; preserve partial result")
}
# Separate documents; explicitly chosen reference seed, not original site seed.
for(doc in c("cfa","home")){
  e<-new.env(parent=globalenv());set.seed(13131L)
  if(doc=="cfa"){
    run("WEB-vignettes-articles-cfa-qmd-code_block-14",chunk("vignettes/articles/cfa.qmd","9eca8543dd439d5063b9681755cb6001bfb68af6",14L),e)
    stopifnot(identical(git("rev-parse",paste0(pin,":inst/examples/ex-cfa.R")),"6a11eb71f9ebf76e7bb1858e0e06b1804aec94be"))
    run("WEB-vignettes-articles-cfa-qmd-code_block-20",paste(readLines(file.path(root,"inst/examples/ex-cfa.R")),collapse="\n"),e)
  } else {
    run("WEB-README-Rmd-code_block-9",chunk("README.Rmd","fef4f2ae49c6f8146f49117491aec101ab7e43ac",9L),e)
    run("WEB-README-Rmd-code_block-56",chunk("README.Rmd","fef4f2ae49c6f8146f49117491aec101ab7e43ac",56L),e)
  }
}
