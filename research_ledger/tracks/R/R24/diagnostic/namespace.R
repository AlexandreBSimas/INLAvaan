# R24 read-only namespace diagnostic. No fit, samples, or fitted-object load.
a <- commandArgs(TRUE); stopifnot(length(a)==2L)
lib <- a[1]; out <- a[2]
write_atomic <- function(x, file) {
  dest <- file.path(out,file); tmp <- paste0(dest,'.tmp')
  write.table(x,tmp,sep='\t',row.names=FALSE,quote=TRUE,na='NA')
  stopifnot(file.rename(tmp,dest))
}
keys <- c('R_LIBS','R_LIBS_USER','R_LIBS_SITE','R_ENVIRON_USER','R_PROFILE_USER','OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS','BLIS_NUM_THREADS')
write_atomic(data.frame(key=keys,value=Sys.getenv(keys,unset=NA_character_)),'environment.tsv')
write_atomic(data.frame(path=.libPaths()),'initial-libpaths.tsv')
.libPaths(c(lib,.libPaths()))
write_atomic(data.frame(path=.libPaths()),'effective-libpaths.tsv')
write_atomic(data.frame(version=as.character(getRversion()),R_home=R.home()),'R-version.tsv')
pkgs <- c('INLAvaan','cli','lavaan','mnormt','pbivnorm','quadprog')
locate <- function(p) {
  x <- find.package(p,quiet=TRUE)
  if (!length(x)) return(data.frame(package=p,path='',version=''))
  x <- normalizePath(x[1],mustWork=TRUE)
  data.frame(package=p,path=x,version=as.character(packageVersion(p,lib.loc=dirname(x))))
}
write_atomic(do.call(rbind,lapply(pkgs,locate)),'selected-before.tsv')
# Pause for exact selected tree identity capture, not authorization for inference.
for (i in seq_len(1200L)) {
  if (file.exists(file.path(out,'NAMESPACE-ONLY'))) break
  Sys.sleep(.1)
}
stopifnot(file.exists(file.path(out,'NAMESPACE-ONLY')))
err <- tryCatch({library(INLAvaan); ''},error=function(e)conditionMessage(e))
loaded <- function(p) {
  if (!p %in% loadedNamespaces()) return(data.frame(package=p,path='',version=''))
  x <- normalizePath(getNamespaceInfo(asNamespace(p),'path'),mustWork=TRUE)
  data.frame(package=p,path=x,version=as.character(packageVersion(p,lib.loc=dirname(x))))
}
write_atomic(do.call(rbind,lapply(pkgs,loaded)),'loaded-after.tsv')
write_atomic(data.frame(error=err),'namespace-result.tsv')
if (nzchar(err)) {message(err);quit(save='no',status=1L)}
stopifnot(normalizePath(find.package('INLAvaan'))==normalizePath(file.path(lib,'INLAvaan')))
quit(save='no',status=0L)
