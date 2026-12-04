# Actual testthat data-frame regression, including list-valued result column.
# Run standalone, not in the package test directory.
args<-commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==1L)
source(file.path(args[1],"reporting.R"))
fixture<-tempfile();dir.create(fixture)
out<-tempfile();dir.create(out)
writeLines('testthat::test_that("report list column fixture", {testthat::expect_true(TRUE);testthat::expect_equal(1+1,2)})',
  file.path(fixture,"test-report-fixture.R"))
r<-testthat::test_dir(fixture,reporter="summary",stop_on_failure=FALSE)
d<-as.data.frame(r)
stopifnot(any(vapply(d,is.list,logical(1))))
s<-write_test_report(r,out)
restored<-readRDS(file.path(out,"testthat.rds"))
rd<-as.data.frame(restored)
scalar<-vapply(d,function(x)is.atomic(x)&&is.null(dim(x)),logical(1))
# Testthat conditions may contain environments; object identity across
# serialization is not a valid semantic test of those environments.
stopifnot(identical(class(restored),class(r)),
          identical(names(rd),names(d)),
          identical(rd[,scalar,drop=FALSE],d[,scalar,drop=FALSE]),
          identical(lapply(rd[,!scalar,drop=FALSE],lengths),
                    lapply(d[,!scalar,drop=FALSE],lengths)))
# In addition check an exact pure-data nested result sentinel.
sentinel<-tempfile();dir.create(sentinel)
pure<-d[,scalar,drop=FALSE]
pure$result<-list(list(status="fixture",detail=c(1,2,3)))
write_test_report(pure,sentinel)
stopifnot(identical(readRDS(file.path(sentinel,"testthat.rds")),pure))
unlink(sentinel,recursive=TRUE)
c<-read.csv(file.path(out,"results.csv"),check.names=FALSE)
stopifnot(nrow(c)==1L,c$passed==2L,c$failed==0L,!c$skipped,!c$error,c$warning==0L,
          all(c("nb","context","user","system","real")%in%names(c)),
          !any(vapply(s,is.list,logical(1))))
stopifnot(inherits(try(write_test_report(r,out),silent=TRUE),"try-error"))
# Preserve RDS even when the result schema is wrong; no success CSV.
bad<-tempfile();dir.create(bad)
stopifnot(inherits(try(write_test_report(data.frame(x=1),bad),silent=TRUE),"try-error"),
          file.exists(file.path(bad,"testthat.rds")),!file.exists(file.path(bad,"results.csv")))
unlink(c(fixture,out,bad),recursive=TRUE)
cat("R12 reporting regression PASS\n")
