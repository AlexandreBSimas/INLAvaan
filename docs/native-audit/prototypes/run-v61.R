# v61: only corrected native Political Democracy fits. Original v60
# targets, reference fits, and common probes are frozen, not recomputed.
args<-commandArgs(trailingOnly=TRUE);stopifnot(length(args)==6L)
out<-args[1];rep<-as.integer(args[2]);lib<-args[3];deps<-args[4]
old<-args[5];src<-args[6]
.libPaths(c(lib,deps,.libPaths()))
library(INLAvaan)
stopifnot(normalizePath(find.package("INLAvaan"))==normalizePath(file.path(lib,"INLAvaan")))
capture.output(sessionInfo(),file=file.path(out,"sessionInfo.txt"))
ns<-asNamespace("INLAvaan")
old_init<-get("native_lisrel_light_init",ns)
env<-new.env(parent=ns)
sys.source(src,env)
assignInNamespace("native_lisrel_light_init",env$native_lisrel_light_init,ns="INLAvaan")
options(inlavaan.backend=NULL,inlavaan.force_r_path=FALSE,inlavaan.force_full_init=FALSE)
dat<-lavaan::PoliticalDemocracy
mod<-"ind60 =~ x1+x2+x3
dem60 =~ y1+y2+y3+y4
dem65 =~ y5+y6+y7+y8
dem60 ~ ind60
dem65 ~ ind60+dem60
y1 ~~ y5
y2 ~~ y4+y6
y3 ~~ y7
y4 ~~ y8
y6 ~~ y8"
set.seed(60000L+rep)
tm<-system.time(f<-INLAvaan::asem(mod,dat,meanstructure=TRUE,std.lv=FALSE,
  nsamp=1000L,verbose=FALSE,test="none",vb_correction=FALSE,
  marginal_method="marggaus",marginal_correction="none",cores=1L,use_gcp=FALSE))
a<-f@external$inlavaan_internal
stopifnot(identical(a$init_method,"native_light"),!is.null(a$native_backend))
key<-as.character(a$partable$names[a$partable$free>0&!duplicated(a$partable$free)])
mode<-as.numeric(a$theta_star_novbc);S<-a$Sigma_theta
pr<-readRDS(file.path(old,"sem_poldem","probe.rds"))
r<-readRDS(file.path(old,"sem_poldem",paste0("reference-",rep),"fit.rds"))
b<-readRDS(file.path(old,"sem_poldem",paste0("native-",rep),"fit.rds"))
stopifnot(identical(key,pr$key),identical(key,r$key),identical(key,b$key),
  all(is.finite(S)),all(diag(S)>0))
invisible(chol((S+t(S))/2))
V<-t(apply(pr$P,1,function(x)c(a$joint_lp(x),a$joint_lp_grad(x))))
st<-max(abs(a$joint_lp_grad(mode))*sqrt(diag(S)))
stopifnot(all(is.finite(V)),is.finite(st))
saveRDS(list(key=key,mode=mode,Sigma=S,evidence=a$mloglik,probe=V,
  mode_value=a$joint_lp(mode),stationarity=st),file.path(out,"fit.rds"))
set.seed(61000L+rep)
et<-system.time(draws<-INLAvaan::sampling(f,type="lavaan",nsamp=1000L,silent=TRUE))
saveRDS(draws,file.path(out,"scientific-draws.rds"))
stopifnot(nrow(draws)==1000L,all(is.finite(draws)))
dg<-data.frame(repetition=rep,init=a$init_method,mode_gap=max(abs(mode-r$mode)/sqrt(diag(r$Sigma))),
  covariance_gap=max(abs(S-r$Sigma)/(1+abs(r$Sigma))),evidence_gap=abs(a$mloglik-r$evidence),
  probe_value_gap=max(abs(V[,1]-r$probe[,1])),
  probe_score_gap=max(abs(V[,-1]-r$probe[,-1])/(1+abs(r$probe[,-1]))),
  stationarity=max(st,r$stationarity),fit_seconds=unname(tm["elapsed"]),
  extraction_seconds=unname(et["elapsed"]))
dg$status<-if(with(dg,mode_gap<=1e-3&&covariance_gap<=1e-3&&evidence_gap<=1e-3&&
  probe_value_gap<=1e-7&&probe_score_gap<=1e-6&&stationarity<=1e-3))
  "PASS_FIT_EQUIVALENCE" else "REVIEW"
write.table(dg,file.path(out,"equivalence.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
print(dg,digits=14)
# Direct original vs corrected vs lavaan sample statistics, after timing.
# old_init uses the original namespace's unchanged build_lavsamplestats.
la<-list(model=mod,data=dat,model.type="sem",meanstructure=TRUE,std.lv=FALSE,
  ceq.simple=TRUE,do.fit=FALSE,parser="old",test="none",verbose=FALSE)
orig<-old_init(la);fix<-env$native_lisrel_light_init(la)
full<-get("with_safe_detectCores",ns)(lavaan::sem(mod,dat,meanstructure=TRUE,
 std.lv=FALSE,ceq.simple=TRUE,do.fit=FALSE,parser="old",test="none",verbose=FALSE))
stopifnot(!is.null(orig),!is.null(fix))
n<-nrow(dat);ov<-fix$lavdata@ov.names[[1L]]
align<-function(M,from) {i<-match(ov,from);stopifnot(!anyNA(i));M[i,i,drop=FALSE]}
O<-align(orig$lavsamplestats@cov[[1L]],orig$lavdata@ov.names[[1L]])
N<-align(fix$lavsamplestats@cov[[1L]],ov)
F<-align(full@SampleStats@cov[[1L]],full@Data@ov.names[[1L]])
checks<-data.frame(n=n,original_cov_gap=max(abs(O-F)),corrected_cov_gap=max(abs(N-F)),
  normalization_identity=max(abs(N-O*(n-1)/n)),
  sample_mean_gap=max(abs(fix$lavsamplestats@mean[[1L]]-
   full@SampleStats@mean[[1L]][match(ov,full@Data@ov.names[[1L]])])))
write.table(checks,file.path(out,"initialization.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
# Predicted old-minus-corrected log likelihood from the exact scatter
# difference, at the original saved common probes. No old optimization.
pred<-vapply(seq_len(nrow(pr$P)),function(i) {
  x<-get("pars_to_x",ns)(pr$P[i,],a$partable,compute_jac=FALSE)
  C<-env$native_model_implied_cov_list(as.numeric(x),a$native_backend)[[1L]]
  -n/2*sum(solve(C)*t(O-N))
},numeric(1))
observed<-b$probe[,1]-V[,1]
d<-data.frame(probe=seq_along(pred),archived_old_minus_corrected=observed,
  predicted_scatter_difference=pred,residual=observed-pred)
write.table(d,file.path(out,"scatter-explanation.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
# Explicit nonstandard scaling/standardization must use full lavaan.
for(opt in list(list(sample.cov.rescale=FALSE),list(likelihood="wishart"),list(std.ov=TRUE)))
 stopifnot(is.null(env$native_lisrel_light_init(c(la,opt))))
stopifnot(checks$original_cov_gap>1e-8,checks$corrected_cov_gap<1e-10,
  checks$normalization_identity<1e-12,checks$sample_mean_gap<1e-10,
  max(abs(d$residual))<1e-7,dg$status=="PASS_FIT_EQUIVALENCE")
cat("V61_GATE\tPASS_NORMALIZATION_REPAIR\n")
