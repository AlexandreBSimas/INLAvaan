# v60 postprocess all fresh process runs; no model refit.
args<-commandArgs(trailingOnly=TRUE);stopifnot(length(args)==1L)
out<-args[1];plan<-read.delim(file.path(out,"plan.tsv"))
rows<-list()
for(case in unique(plan$case))for(rep in 1:3) {
  r<-file.path(out,case,paste0("reference-",rep),"fit.rds")
  n<-file.path(out,case,paste0("native-",rep),"fit.rds")
  if(!file.exists(r)||!file.exists(n))next
  a<-readRDS(r);b<-readRDS(n)
  same<-identical(a$key,b$key)&&identical(dim(a$Sigma),dim(b$Sigma))
  if(!same) {
    rows[[length(rows)+1L]]<-data.frame(case=case,repetition=rep,
      mode_gap=NA_real_,covariance_gap=NA_real_,evidence_gap=NA_real_,
      probe_value_gap=NA_real_,probe_score_gap=NA_real_,stationarity=NA_real_,
      status="REVIEW_COORDINATES")
    next
  }
  md<-max(abs(a$mode-b$mode)/sqrt(diag(a$Sigma)))
  cv<-max(abs(a$Sigma-b$Sigma)/(1+abs(a$Sigma)))
  ev<-abs(a$evidence-b$evidence)
  v<-max(abs(a$probe[,1]-b$probe[,1]))
  g<-max(abs(a$probe[,-1]-b$probe[,-1])/(1+abs(a$probe[,-1])))
  st<-max(a$stationarity,b$stationarity)
  rows[[length(rows)+1L]]<-data.frame(case=case,repetition=rep,
    mode_gap=md,covariance_gap=cv,evidence_gap=ev,probe_value_gap=v,
    probe_score_gap=g,stationarity=st,
    status=if(md<=1e-3&&cv<=1e-3&&ev<=1e-3&&v<=1e-7&&g<=1e-6&&st<=1e-3)
      "PASS_FIT_EQUIVALENCE" else "REVIEW")
}
if(length(rows))write.table(do.call(rbind,rows),file.path(out,"equivalence.tsv"),
  sep="\t",row.names=FALSE,quote=FALSE)
cat("V60_POSTPROCESS\t",length(rows),"\n",sep="")
