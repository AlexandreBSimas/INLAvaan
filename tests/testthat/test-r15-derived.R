test_that("named derived draw boundary preserves IDs, original rows and undefined values",{
  skip_on_cran()
  m<-methods::new("lavModel")
  m@def.function<-function(x)c(sum=x[1]+x[2],ratio=1/x[1],never=log(-x[1]^2-1))
  int<-list(partable=list(op=c("~","~",":=",":=",":="),free=c(1L,2L,0L,0L,0L),
    names=c("a","b","sum","ratio","never"),lhs=c("y","y","sum","ratio","never")),lavmodel=m)
  a<-cbind(a=c(0,1,2),b=c(4,5,6));rownames(a)<-paste0("draw",1:3)
  # Capture and assert deliberate warnings rather than hide or allow stray ones.
  observed<-list()
  collect<-function(x)withCallingHandlers(r13_append_defined(int,x),warning=function(w){
    observed[[length(observed)+1L]]<<-list(class=class(w),message=conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  z<-collect(a);zp<-collect(a[,c("b","a"),drop=FALSE])
  expect_equal(sum(vapply(observed,function(w)"inlavaan_joint_undefined"%in%w$class,logical(1))),2L)
  # Upstream sample_defpars intentionally muffles callback NaN warnings;
  # the classed joint-undefined warning is the observable boundary contract.
  # Original raw diagnostic NaN warnings remain in the immutable receipt.
  expect_equal(sum(vapply(observed,function(w)grepl("NaNs produced",w$message,fixed=TRUE),logical(1))),0L)
  expect_length(observed,2L)
  dest<-Sys.getenv("R16_EVIDENCE",unset="")
  if(nzchar(dest))saveRDS(observed,file.path(dest,"derived-deliberate-warnings.rds"))
  expect_identical(rownames(z),rownames(a))
  expect_identical(unname(z[,"sum"]),c(4,6,8))
  expect_identical(attr(z,"derived_draws"),attr(zp,"derived_draws"))
  expect_identical(attr(z,"derived_row_index"),1:3)
  expect_equal(attr(z,"undefined_joint_parameters"),c(ratio=1/3,never=1))
  expect_identical(unname(attr(z,"derived_draws")[,"ratio"]),c(Inf,1,.5))
  expect_true(all(!is.finite(attr(z,"derived_draws")[,"never"])))
  expect_false(any(c("ratio","never")%in%colnames(z)))
  expect_error(r13_append_defined(int,a[,1,drop=FALSE]),class="inlavaan_comparison_unsupported")
})

test_that("installed definition boundary retains actual lavaan mediation dependent expressions",{
  skip_on_cran()
  set.seed(11)
  X<-rnorm(100);M<-.5*X+rnorm(100);Y<-.7*M+rnorm(100)
  dat<-data.frame(X=X,M=M,Y=Y)
  mod<-"Y ~ c*X
  M ~ a*X
  Y ~ b*M
  ab := a*b
  total := c+ab
  via := 2*total"
  fit0<-lavaan::sem(mod,dat,meanstructure=TRUE,do.fit=FALSE,ceq.simple=TRUE)
  pt<-fit0@ParTable;pt$names<-ifelse(nzchar(pt$label),pt$label,paste0(pt$lhs,pt$op,pt$rhs))
  pt$names[pt$op==":="]<-pt$lhs[pt$op==":="]
  f<-pt$names[pt$free>0L&!duplicated(pt$free)]
  a<-matrix(.5,3L,length(f),dimnames=list(paste0("draw",1:3),f))
  a[,"a"]<-c(0,1,2);a[,"b"]<-c(4,5,6);a[,"c"]<-c(-1,0,1)
  int<-list(partable=pt,lavmodel=fit0@Model)
  z<-r13_append_defined(int,a);zp<-r13_append_defined(int,a[,rev(seq_along(f)),drop=FALSE])
  expect_identical(attr(z,"derived_draws"),attr(zp,"derived_draws"))
  expect_identical(unname(z[,"ab"]),c(0,5,12))
  expect_identical(unname(z[,"total"]),c(-1,5,13))
  expect_identical(unname(z[,"via"]),c(-2,10,26))
  expect_identical(rownames(z),rownames(a))
})
