# v47: frozen old reference plus two new multivariate reference fixtures.
# Pure R. No previous reference integrations repeated.
args<-commandArgs(trailingOnly=TRUE);stopifnot(length(args)==1L)
out<-args[1]
source(file.path(out,"source","predictive-posterior-pilot.R"))
source(file.path(out,"source","predictive-deletion-lowrank.R"))
capture.output(sessionInfo(),file=file.path(out,"sessionInfo.txt"))
ref<-read.delim(file.path(out,"SCORE44.tsv"),header=FALSE,sep="\t",
 col.names=c("record","label","case","lpd","p_waic","log_cpo",
 "gauss_lpd","gauss_waic","quad_lpd","quad_waic","quad_cpo","first_lpd",
 "first_cpo","lpd_exists","cpo_exists","min_eig","max_eig"))
old<-read.delim(file.path(out,"CASE45.tsv"),header=FALSE,sep="\t",
 col.names=c("record","label","order","case","lpd","p_waic","cpo","direct","laplace","ess"))
stopifnot(nrow(ref)==104L,nrow(old)==416L)
results<-list();refs<-list()
checkpoint<-function() {
  if(length(results)) {
    saveRDS(results,file.path(out,"results.rds"))
    write.table(do.call(rbind,results),file.path(out,"cases.tsv"),
      sep="\t",row.names=FALSE,quote=FALSE)
  }
}
for(label in names(reg44_fixtures())) {
  d<-reg44_fixtures()[[label]];r<-ref[ref$label==label,];r<-r[order(r$case),]
  a<-old[old$label==label&old$order==65L,];a<-a[order(a$case),]
  stopifnot(identical(as.integer(r$case),seq_len(nrow(d))),
    identical(as.integer(a$case),seq_len(nrow(d))))
  results[[label]]<-pred47_case(matrix(d$x,ncol=1),d$y,r$log_cpo,label,a$laplace)
  checkpoint()
}
for(label in names(pred47_new_fixtures())) {
  d<-pred47_new_fixtures()[[label]]
  a<-pred47_reference(d$X,d$y);b<-pred47_reference(d$X,d$y,16,.01)
  rg<-max(abs(a-b));dg<-max(abs(b[,"cpo"]-b[,"direct"]));eg<-max(b[,"edge"])
  cat(sprintf("REF47\t%s\t%.17g\t%.17g\t%.17g\n",label,rg,dg,eg))
  refs[[label]]<-list(coarse=a,fine=b)
  saveRDS(refs,file.path(out,"new-references.rds"))
  stopifnot(rg<1e-8,dg<1e-8,eg<1e-12)
  results[[label]]<-pred47_case(d$X,d$y,b[,"cpo"],label)
  checkpoint()
}
z<-do.call(rbind,results)
write.table(z,file.path(out,"cases.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
saveRDS(results,file.path(out,"results.rds"))
summary<-do.call(rbind,lapply(results,function(a) {
  # Statistical review, not a hard numerical gate. Missing/indefinite
  # one-step results remain explicit, not filtered into a PASS.
  data.frame(label=a$label[1],n=nrow(a),q=a$q[1],pd_updates=sum(a$lowrank_pd),
    one_finite=sum(is.finite(a$one_step)),
    max_one_vs_refit=if(all(is.finite(a$one_vs_refit)))max(a$one_vs_refit) else Inf,
    max_one_error=if(all(is.finite(a$one_error)))max(a$one_error) else Inf,
    max_refit_error=max(a$refit_error),
    warm_iterations=sum(a$warm_iterations),cold_iterations=sum(a$cold_iterations),
    warm_evals=sum(a$warm_evals),cold_evals=sum(a$cold_evals),
    review=if(max(a$refit_error)<=.10)"PASS_PILOT" else "REVIEW")
}))
write.table(summary,file.path(out,"summary.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
print(summary,digits=12)
stopifnot(nrow(z)==252L,all(z$warm_stationarity<1e-6),
  all(z$cold_stationarity<1e-6))
cat("V47_GATE\tPASS\n")
