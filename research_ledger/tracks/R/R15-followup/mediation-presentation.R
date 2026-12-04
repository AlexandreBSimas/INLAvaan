# Read-only exact W1 mediation presentation recovery. No fit call.
args<-commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==5L)
lib<-normalizePath(args[1]);saved<-normalizePath(args[2]);source95<-normalizePath(args[3]);source90<-normalizePath(args[4]);out<-args[5]
stopifnot(!file.exists(out));dir.create(out,recursive=TRUE)
.libPaths(c(lib,.libPaths()));library(INLAvaan)
stopifnot(normalizePath(find.package("INLAvaan"))==normalizePath(file.path(lib,"INLAvaan")),
  unname(INLAvaan:::engine_lock()[["commit"]])=="fff59840ee530f7fbe805af2bde443df8202e585")
# The article attaches only INLAvaan; _common.R sets output/knitr hooks.
# Apply exact shared setup (provided by runner next to source chunk).
source(file.path(dirname(source95),"_common.R"))
fit<-readRDS(saved);stopifnot(inherits(fit,"INLAvaan"))
i<-get_inlavaan_internal(fit);stopifnot(length(i$theta_star)==7L,nrow(i$summary)==9L)
options(digits=17)
writeLines(c(capture.output(sessionInfo()),search(),find("parameterestimates"),
  environmentName(environment(get("parameterestimates")))),file.path(out,"isolated-session.txt"))
stopifnot(identical(get("parameterestimates"),INLAvaan::parameterestimates))
a<-INLAvaan::parameterestimates(fit)
b<-INLAvaan::parameterestimates(fit,level=.90)
required<-c("lhs","op","rhs","label","est","se","ci.lower","ci.upper")
stopifnot(all(required%in%names(a)),all(required%in%names(b)))
env<-new.env(parent=globalenv());env$fit<-fit
# Execute exactly the original presentation chunks, not the model fit.
expr<-parse(source95);for(e in expr)eval(e,env)
stopifnot(identical(env$pe,a))
inline_names<-c("a","b","c","c_lo","c_hi","ab","ab_lo","ab_hi","tot")
inline<-mget(inline_names,env,inherits=FALSE)
stopifnot(all(lengths(inline)==1L),all(is.finite(as.numeric(unlist(inline)))))
r90<-eval(parse(source90),env)
stopifnot(identical(env$pe,b),identical(r90,b[b$op==":=",]),nrow(r90)==2L)
map<-INLAvaan:::pe_table(fit)
j<-which(!is.na(map$summary_row));sj<-map$summary_row[j]
stopifnot(length(j)==9L,!anyDuplicated(sj),setequal(sj,seq_len(9L)),
  identical(unname(a$est[j]),unname(i$summary$Mean[sj])),
  identical(unname(a$se[j]),unname(i$summary$SD[sj])),
  identical(unname(a$ci.lower[j]),unname(i$summary[["2.5%"]][sj])),
  identical(unname(a$ci.upper[j]),unname(i$summary[["97.5%"]][sj])),
  all(is.finite(unlist(b[j,c("est","se","ci.lower","ci.upper")]))),
  all(b$ci.lower[j]>=a$ci.lower[j]),all(b$ci.upper[j]<=a$ci.upper[j]))
saveRDS(list(pe95=a,pe90=b,defined90=r90,inline=inline,summary_map=map),file.path(out,"presentation.rds"))
for(n in c("a","b","r90","map"))write.table(get(n),file.path(out,paste0(n,".tsv")),sep="\t",row.names=FALSE,qmethod="double")
write.table(data.frame(id=inline_names,value=unlist(inline,use.names=FALSE)),file.path(out,"inline.tsv"),sep="\t",row.names=FALSE,qmethod="double")
# Reproduce actual attachment ordering from original capture, then compare
# unqualified and explicit namespace resolution on the identical saved fit.
library(lavaan);library(blavaan);library(tidyverse)
masked<-parameterestimates(fit)
writeLines(c(search(),find("parameterestimates"),environmentName(environment(get("parameterestimates"))),
  paste("columns",paste(names(masked),collapse=","))),file.path(out,"masked-session.txt"))
write.table(masked,file.path(out,"masked.tsv"),sep="\t",row.names=FALSE,qmethod="double")
stopifnot(!all(c("ci.lower","ci.upper")%in%names(masked)),identical(INLAvaan::parameterestimates(fit),a),
  identical(INLAvaan::parameterestimates(fit,level=.90),b))
writeLines(c("PASS: isolated original article presentation and explicit namespace agree; mixed-session masking reproduced.",
  "95% full table and 90% derived table complete; nine inline values; no fit rerun."),file.path(out,"status.txt"))
