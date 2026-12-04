# v49: only ordinary case 9, all other v48 cases frozen.
args<-commandArgs(trailingOnly=TRUE);stopifnot(length(args)==3L)
out<-args[1];.libPaths(c(args[2],args[3],.libPaths()))
library(INLAvaan)
stopifnot(normalizePath(find.package("INLAvaan"))==
          normalizePath(file.path(args[2],"INLAvaan")))
capture.output(sessionInfo(),file=file.path(out,"sessionInfo.txt"))
old<-read.delim(file.path(out,"cases48.tsv"),stringsAsFactors=FALSE)
stopifnot(nrow(old)==6L,!anyDuplicated(old[,c("label","case")]),
          sum(old$status=="PASS_REFIT_EQUIVALENCE")==5L)
bad<-old[old$status!="PASS_REFIT_EQUIVALENCE",]
stopifnot(nrow(bad)==1L,bad$label=="ordinary",bad$case==9L,
          bad$warm_stationarity>=1e-4,bad$target_gap<1e-7,
          bad$score_gap<1e-6,bad$logZ_gap<1e-3,bad$mode_gap<1e-3,
          bad$cold_stationarity<1e-4)
env<-new.env(parent=asNamespace("INLAvaan"))
for(f in c("predictive-row-derivatives.R","predictive-lisrel-jet.R",
            "predictive-ordinary-jet.R","predictive-gcp-jet.R",
            "predictive-sem-deletion.R","predictive-sem-polish.R"))
  sys.source(file.path(out,"source",f),env)
a<-env$sem49_case(lavaan::HolzingerSwineford1939,FALSE,"listwise","ordinary",out,bad)
write.table(a,file.path(out,"case49.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
stopifnot(nrow(a)==1L,a$case==9L,a$status=="PASS_REFIT_EQUIVALENCE",
  a$target_gap<1e-7,a$score_gap<1e-6,a$warm_stationarity<1e-4,
  a$frozen_cold_cpo_gap<1e-3)
cat("V49_GATE\tPASS\n")
