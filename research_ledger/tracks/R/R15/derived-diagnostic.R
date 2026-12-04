# R15 minimal no-build reproduction and source-overlay validation.
# Run on retained exact R14 package; never modify installed namespace/files.
args<-commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==3L)
lib<-normalizePath(args[1]);patch<-normalizePath(args[2]);out<-args[3]
stopifnot(!file.exists(out));dir.create(out,recursive=TRUE)
.libPaths(c(lib,.libPaths()));library(INLAvaan)
stopifnot(normalizePath(find.package("INLAvaan"))==normalizePath(file.path(lib,"INLAvaan")))
ns<-asNamespace("INLAvaan");fn<-function(n)get(n,ns,inherits=FALSE)
writeLines(c(capture.output(sessionInfo()),capture.output(fn("engine_lock")())),file.path(out,"session.txt"))
stopifnot(unname(fn("engine_lock")()[["commit"]])=="ab03ddc2f707864e8ef8f1dd99190ca877ada91c")
m<-methods::new("lavModel")
m@def.function<-function(x)c(sum=x[1]+x[2],ratio=1/x[1])
int<-list(partable=list(op=c("~","~",":=",":="),free=c(1L,2L,0L,0L),
  names=c("a","b","sum","ratio"),lhs=c("y","y","sum","ratio")),lavmodel=m)
a<-cbind(a=c(0,1,2),b=c(4,5,6));rownames(a)<-paste0("draw",1:3)
inspect<-function(fun,x) {
  vals<-lapply(seq_len(nrow(x)),function(i)fun(x[i,]))
  mat<-do.call(rbind,vals)
  list(input_names=colnames(x),outputs=vals,output_names=lapply(vals,names),
    dimensions=dim(mat),column_names=colnames(mat),matrix=mat)
}
named<-inspect(m@def.function,a);positional<-inspect(m@def.function,unname(a))
original<-tryCatch(fn("r13_append_defined")(int,a),error=function(e)list(class=class(e),message=conditionMessage(e)))
saveRDS(list(named=named,positional=positional,original=original),file.path(out,"original-reproduction.rds"))
writeLines(c(capture.output(dput(named)),capture.output(dput(positional)),capture.output(dput(original))),file.path(out,"original-reproduction.txt"))
# Classify actual output; do not silently pass a different cause.
stopifnot(identical(named$column_names,c("sum.a","ratio.a")),
  identical(positional$column_names,c("sum","ratio")),
  identical(named$dimensions,c(3L,2L)),identical(positional$dimensions,c(3L,2L)),
  "subscriptOutOfBoundsError"%in%original$class)
env<-new.env(parent=ns);sys.source(patch,envir=env)
corrected<-env$r13_append_defined
warns<-character()
capture<-function(obj,x)withCallingHandlers(corrected(obj,x),inlavaan_joint_undefined=function(w){
  warns<<-c(warns,conditionMessage(w));invokeRestart("muffleWarning")
})
z<-capture(int,a)
stopifnot(identical(z[,"sum"],setNames(c(4,6,8),rownames(a))),
  !("ratio"%in%colnames(z)),identical(rownames(z),rownames(a)),
  identical(unname(attr(z,"undefined_joint_parameters")),1/3),
  identical(attr(z,"derived_row_index"),1:3),
  identical(unname(attr(z,"derived_draws")[,"ratio"]),c(Inf,1,.5)))
zperm<-capture(int,a[,c("b","a"),drop=FALSE])
stopifnot(identical(attr(z,"derived_draws"),attr(zperm,"derived_draws")))
# Original website mediation data/model, actual lavaan generated definition
# callback, no Bayesian fit and no optimization. Preserve data and free IDs.
set.seed(11);n<-100;X<-rnorm(n);M<-.5*X+rnorm(n);Y<-.7*M+rnorm(n)
dat<-data.frame(X=X,Y=Y,M=M)
model<-"Y ~ c*X
M ~ a*X
Y ~ b*M
ab := a*b
total := c + (a*b)"
check_generated<-function(model,extended=FALSE){
  fit0<-lavaan::sem(model,dat,meanstructure=TRUE,do.fit=FALSE,ceq.simple=TRUE)
  pt<-fit0@ParTable;rows<-which(pt$free>0L & !duplicated(pt$free))
  stopifnot(identical(as.integer(pt$free[rows]),seq_along(rows)))
  # Use actual lavaan free-index identities, with unique labels or row names.
  pt$names<-ifelse(nzchar(pt$label),pt$label,paste0(pt$lhs,pt$op,pt$rhs))
  pt$names[pt$op==":="]<-pt$lhs[pt$op==":="]
  f<-pt$names[rows];stopifnot(all(c("a","b","c")%in%f),!anyDuplicated(f))
  a<-matrix(.5,3,length(f),dimnames=list(paste0("draw",1:3),f))
  a[,"a"]<-c(0,1,2);a[,"b"]<-c(4,5,6);a[,"c"]<-c(-1,0,1)
  obj<-list(partable=pt,lavmodel=fit0@Model)
  out_named<-inspect(fit0@Model@def.function,a)
  out_position<-inspect(fit0@Model@def.function,unname(a))
  z<-capture(obj,a);zp<-capture(obj,a[,rev(seq_along(f)),drop=FALSE])
  D<-attr(z,"derived_draws")
  stopifnot(identical(D,attr(zp,"derived_draws")),identical(rownames(D),rownames(a)),
    identical(unname(D[,"ab"]),c(0,5,12)),identical(unname(D[,"total"]),c(-1,5,13)))
  if(extended){
    stopifnot(identical(unname(D[,"via"]),c(-2,10,26)),
      all(!is.finite(D[,"never"])),sum(is.finite(D[,"ratio"]))==2L,
      all(c("ratio","never")%in%names(attr(z,"undefined_joint_parameters"))),
      !any(c("ratio","never")%in%colnames(z)),nrow(z)==3L)
    marg<-suppressWarnings(fn("defined_draws")(D))
    stopifnot(length(marg[["ratio"]])==2L,length(marg[["never"]])==0L)
  }
  list(partable=pt,free_ids=pt$free[rows],names=f,callback=deparse(fit0@Model@def.function),
    named=out_named,positional=out_position,aligned=z,permuted=zp)
}
mediation<-check_generated(model)
extended<-check_generated(paste(model,"via := 2*total","ratio := 1/a","never := log(-a*a-1)",sep="\n"),TRUE)
saveRDS(list(synthetic=z,permuted=zperm,mediation=mediation,extended=extended,warnings=warns),file.path(out,"corrected.rds"))
writeLines(c("Actual generated callback output identities:",capture.output(dput(mediation$named)),capture.output(dput(mediation$positional)),
  capture.output(dput(extended$positional)),warns),file.path(out,"corrected.txt"))
writeLines("PASS: minimal reproduction and source overlay; not package build or full suite",file.path(out,"status.txt"))
