# Targeted refinement of the sole v45 failed check. No other cases repeated.
args<-commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==1L)
out<-args[1]
for(f in c("predictive-posterior-pilot.R","predictive-deletion-aghq.R",
            "predictive-deletion-refine.R"))
  source(file.path(out,"source",f))
capture.output(sessionInfo(),file=file.path(out,"sessionInfo.txt"))
old<-read.delim(file.path(out,"CASE45.tsv"),header=FALSE,sep="\t",
 col.names=c("record","label","order","case","lpd","p_waic","cpo",
             "direct","laplace","ess"))
ref<-read.delim(file.path(out,"SCORE44.tsv"),header=FALSE,sep="\t",
 col.names=c("record","label","case","lpd","p_waic","log_cpo",
 "gauss_lpd","gauss_waic","quad_lpd","quad_waic","quad_cpo","first_lpd",
 "first_cpo","lpd_exists","cpo_exists","min_eig","max_eig"))
stopifnot(nrow(old)==416L,nrow(ref)==104L)
a<-old[old$order==65L,]
bad<-a[abs(a$cpo-a$direct)>=1e-7,]
stopifnot(nrow(a)==104L,nrow(bad)==1L,bad$label=="outlier",bad$case==12L)
r<-ref[ref$label=="outlier"&ref$case==12L,]
stopifnot(nrow(r)==1L,abs(bad$cpo-r$log_cpo)<1e-7)
d<-reg44_fixtures()$outlier;i<-12L
target<-pred45_target(d$x[-i],d$y[-i])
ans<-do.call(rbind,lapply(c(97L,129L),function(order) {
  tm<-system.time({
    rule<-pred46_rule(order)
    m<-vapply(0:6,function(k)sum(rule$w*rule$x^k),numeric(1))
    stopifnot(max(abs(m-c(1,0,1,0,3,0,15)))<1e-9)
    g<-pred45_integrate(target,rule)
    direct<-unname(pred45_predict(g,d$x[i],d$y[i])["lpd"])
  })[["elapsed"]]
  data.frame(order=order,logZ_deleted=g$logZ,direct=direct,
    frozen_ratio=bad$cpo,reference=r$log_cpo,
    ratio_gap=abs(direct-bad$cpo),reference_gap=abs(direct-r$log_cpo),
    stationarity=target$stationary,elapsed=tm)
}))
write.table(ans,file.path(out,"refinement.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
print(ans,digits=17)
# Same original direct-consistency tolerance, plus direct reference and
# two-order stability checks. Do not revise the v45 ratio or other cases.
stopifnot(all(is.finite(as.matrix(ans))),all(ans$ratio_gap<1e-7),
 all(ans$reference_gap<1e-7),abs(diff(ans$direct))<1e-7,
 abs(diff(ans$logZ_deleted))<1e-7,all(ans$stationarity<1e-5))
cat("V46_GATE\tPASS\n")
