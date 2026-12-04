# v48 targeted new experiment; no C++ sourceCpp or older tests repeated.
args<-commandArgs(trailingOnly=TRUE);stopifnot(length(args)==3L)
out<-args[1];.libPaths(c(args[2],args[3],.libPaths()))
library(INLAvaan)
stopifnot(normalizePath(find.package("INLAvaan"))==
          normalizePath(file.path(args[2],"INLAvaan")))
capture.output(sessionInfo(),file=file.path(out,"sessionInfo.txt"))
env<-new.env(parent=asNamespace("INLAvaan"))
for(f in c("predictive-row-derivatives.R","predictive-lisrel-jet.R",
            "predictive-ordinary-jet.R","predictive-gcp-jet.R","predictive-sem-deletion.R"))
  sys.source(file.path(out,"source",f),env)
d<-lavaan::HolzingerSwineford1939
res<-list()
for(label in c("ordinary","gcp","FIML_gcp")) {
  dat<-d
  if(label=="FIML_gcp") {
    dat$x2[seq(2,nrow(dat),19)]<-NA
    dat$x5[seq(3,nrow(dat),17)]<-NA
  }
  res[[label]]<-env$sem48_case(dat,label!="ordinary",
    if(label=="FIML_gcp")"ML" else "listwise",label,out)
}
a<-do.call(rbind,res)
write.table(a,file.path(out,"cases.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
stopifnot(nrow(a)==6L,all(a$target_gap<1e-7),all(a$score_gap<1e-6),
          all(a$status=="PASS_REFIT_EQUIVALENCE"))
cat("V48_GATE\tPASS\n")
