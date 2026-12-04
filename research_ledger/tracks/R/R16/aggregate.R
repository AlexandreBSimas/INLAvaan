# Coverage-aware result aggregation. Resumed IDs are not list offsets.
r16_aggregate <- function(results, expected) {
  stopifnot(is.integer(expected),length(expected)>0L,!anyNA(expected),
    !anyDuplicated(expected),all(expected>0L),is.list(results))
  if(length(results)!=length(expected)||any(vapply(results,is.null,logical(1))))
    stop("Result cardinality or missing case")
  ids<-vapply(results,function(x){
    if(!is.data.frame(x)||nrow(x)!=1L||!all(c("case","status")%in%names(x))||
       length(x$case)!=1L||!is.numeric(x$case)||!is.finite(x$case)||
       x$case!=floor(x$case)||length(x$status)!=1L||is.na(x$status)||
       !x$status%in%c("PASS","REVIEW"))stop("Invalid result record")
    as.integer(x$case)
  },integer(1))
  if(!identical(unname(ids),expected))stop("Wrong or ambiguous case coverage/order")
  out<-do.call(rbind,results)
  stopifnot(nrow(out)==length(expected),identical(as.integer(out$case),expected))
  list(rows=out,all_pass=all(out$status=="PASS"))
}
