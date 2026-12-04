# Pure R v45 pilot. No INLAvaan fitting, C++ compilation, or repeat of
# v44 reference integrations. The exact v44 casewise reference is frozen.
args<-commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==1L)
out<-args[1]
source(file.path(out,"source","predictive-posterior-pilot.R"))
source(file.path(out,"source","predictive-deletion-aghq.R"))
capture.output(sessionInfo(),file=file.path(out,"sessionInfo.txt"))
r<-read.delim(file.path(out,"SCORE44.tsv"),header=FALSE,sep="\t",
  col.names=c("record","label","case","lpd","p_waic","log_cpo",
    "gauss_lpd","gauss_waic","quad_lpd","quad_waic","quad_cpo",
    "first_lpd","first_cpo","lpd_exists","cpo_exists","min_eig","max_eig"))
stopifnot(nrow(r)==104L,all(r$record=="SCORE44"),
  all(is.finite(as.matrix(r[,c("lpd","p_waic","log_cpo")]))))
for(o in c(9L,17L,33L,65L)) {
  a<-pred45_rule(o)
  m<-vapply(0:6,function(k)sum(a$w*a$x^k),numeric(1))
  stopifnot(max(abs(m-c(1,0,1,0,3,0,15)))<1e-9)
}
results<-list()
for(label in names(reg44_fixtures())) {
  ref<-r[r$label==label,];ref<-ref[order(ref$case),]
  results[[label]]<-pred45_case(reg44_fixtures()[[label]],ref,label)
}
saveRDS(results,file.path(out,"results.rds"))
# Gates fixed in advance; archive raw results even if a gate fails.
for(label in names(results)) {
  a<-results[[label]][["65"]]
  stopifnot(all(is.finite(a$gap)),max(a$gap)<1e-7,
    a$direct<1e-7,a$refine<1e-5)
}
cat("V45_GATE\tPASS\n")
