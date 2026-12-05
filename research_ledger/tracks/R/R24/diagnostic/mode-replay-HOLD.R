# Proposal ONLY, not authorized for local execution by R24.
# Read exact nonlinear RDS, no original samples regenerated, no fitting.
# Outer receiving supervisor must verify original archive/RDS, retained U
# package and dependency identities; preserve original saved mode and trace.
a <- commandArgs(TRUE); stopifnot(length(a)==3L)
lib<-a[1]; .libPaths(c(lib,.libPaths())); library(INLAvaan)
stopifnot(normalizePath(find.package('INLAvaan'))==normalizePath(file.path(lib,'INLAvaan')),as.character(getRversion())=='4.6.2')
d <- readRDS(a[2]); stopifnot(identical(names(d),c('y1~~y5','y2~~y4','y2~~y6','y3~~y7','y4~~y8','y6~~y8')))
f <- get('dsnorm',asNamespace('INLAvaan'),inherits=FALSE); out <- list()
for(n in names(d)) {
  q<-d[[n]]$fit; p<-q$sn_params; s<-q$summary; interval<-range(q$pdf_data$x);stopifnot(identical(interval,unname(s['Mean']+c(-4,4)*s['SD'])),length(d[[n]]$draws)==1000L)
  trace<-list(); obj<-function(x) {v<-f(x,p['xi'],p['omega'],p['alpha']);trace[[length(trace)+1L]]<<-c(x=x,value=v);v}
  z<-stats::optimize(obj,interval=interval,maximum=TRUE,tol=1e-8*diff(range(interval)))
  out[[n]]<-list(saved_parameters=p,saved_interval=interval,saved_summary=s,replay=z,new_objective_trace=do.call(rbind,trace))
}
saveRDS(list(scope='NEW same-parameter optimizer diagnostic only; NOT original trace',rows=out),a[3])
