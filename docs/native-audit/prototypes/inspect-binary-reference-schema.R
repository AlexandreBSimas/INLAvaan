# Read-only schema diagnostics; no evaluation of stored functions,
# no proposal training and no archived draw values exported.
args<-commandArgs(trailingOnly=TRUE);stopifnot(length(args)==4L)
stage<-args[1];out<-args[2];.libPaths(c(args[3],args[4],.libPaths()))
library(INLAvaan)
stopifnot(normalizePath(find.package("INLAvaan"))==
 normalizePath(file.path(args[3],"INLAvaan")))
records<-list();errors<-FALSE
clean<-function(s)gsub("[\t\r\n]"," ",s)
visit<-function(x,path,depth=0L) {
  if(length(records)>=3000L)return(invisible(NULL))
  nm<-names(x);dims<-dim(x)
  cn<-if(length(dims)>=2L)dimnames(x)[[2L]] else NULL
  records[[length(records)+1L]]<<-data.frame(path=clean(path),
    class=clean(paste(class(x),collapse=",")),type=typeof(x),
    length=length(x),dim=paste(dims,collapse="x"),
    names=clean(paste(head(nm,80),collapse="|")),
    columns=clean(paste(head(cn,80),collapse="|")),
    stringsAsFactors=FALSE)
  if(depth>=6L||!is.list(x)||is.data.frame(x)||is.object(x)&&!is.list(x))
    return(invisible(NULL))
  for(i in seq_len(min(length(x),80L))) {
    key<-if(!is.null(nm)&&!is.na(nm[i])&&nzchar(nm[i]))nm[i] else paste0("[",i,"]")
    visit(x[[i]],paste0(path,"/",key),depth+1L)
  }
  invisible(NULL)
}
for(f in c("rare-v11.rds","balanced-v12.rds","structural-v17.rds")) {
  tryCatch({x<-readRDS(file.path(stage,f));visit(x,f);rm(x);gc()},
    error=function(e){errors<<-TRUE;cat(f,conditionMessage(e),"\n")})
}
if(length(records))write.table(do.call(rbind,records),file.path(out,"reference-schema.tsv"),
 sep="\t",row.names=FALSE,quote=TRUE)
if(errors)quit(status=1L)
cat("REFERENCE_SCHEMA\tPASS\n")
