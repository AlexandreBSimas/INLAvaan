# R13 research fixture, NOT a CRAN package test or local dispatch.
# Use an already built package from the exact clean source and retain its
# build/install receipt. This script checks source and installed path, not
# cryptographically the provenance of the compiled installed library.
args<-commandArgs(trailingOnly=TRUE)
if(!length(args)%in%c(5L,6L))stop("role U|N|C, clone, installed-library, fixed_points.tsv, new output directory [, corrected immutable commit]")
role<-args[1];clone<-normalizePath(args[2]);lib<-normalizePath(args[3])
table<-normalizePath(args[4]);out<-args[5]
pin<-switch(role,U="bc4dad12291ed365c68eb87179b10eb858a93b1d",
                 N="78422dde404023aeae8d0071d0f7754c5106615a",C=if(length(args)==6L&&grepl("^[0-9a-f]{40}$",args[6]))args[6] else stop("C requires centrally pinned corrected commit"),stop("unknown role"))
git<-function(...)system2("git",c("-C",shQuote(clone),...),stdout=TRUE,stderr=TRUE)
stopifnot(identical(git("rev-parse",paste0(pin,"^{commit}")),pin))
# Launcher builds the exact git archive; installed-library receipt mandatory.
# The source clone need not be checked out at this pin.
if(file.exists(out))stop("refuse overwrite")
dir.create(out,recursive=TRUE)
.libPaths(c(lib,.libPaths()))
library(INLAvaan)
stopifnot(normalizePath(find.package("INLAvaan"))==normalizePath(file.path(lib,"INLAvaan")))
options(inlavaan.native_curvature=FALSE,inlavaan.native_path=FALSE,inlavaan.native_taylor=FALSE)
ns<-asNamespace("INLAvaan");fn<-function(n)get(n,envir=ns,inherits=FALSE)
lock<-fn("engine_lock")()
stopifnot(unname(lock[["commit"]])=="ab03ddc2f707864e8ef8f1dd99190ca877ada91c")
writeLines(c(role,pin,capture.output(sessionInfo()),capture.output(lock)),file.path(out,"provenance.txt"))
ref<-read.delim(table,stringsAsFactors=FALSE,check.names=FALSE)
stopifnot(nrow(ref)==36L)
results<-list(); maps<-list()
for(i in seq_len(nrow(ref))){
  row<-ref[i,];q<-row$q;p<-3L*q
  missing<-tolower(as.character(row$missing))=="true"
  X<-outer(seq_len(24),seq_len(p),function(i,j)((17*i+11*j+7*i*j)%%37-18)/10)
  colnames(X)<-paste0("y",seq_len(p))
  if(missing)X[outer(seq_len(24),seq_len(p),function(i,j)i%%11==0|(i+3*j)%%13==0)]<-NA_real_
  factors<-paste0("f",seq_len(q))
  load<-vapply(seq_len(q),function(j)paste0(factors[j]," =~ 1*y",3*j-2,
    " + y",3*j-1," + y",3*j),"")
  syntax<-paste(c(load,if(q==2L)"f1 ~~ f2",
    paste0(c(colnames(X),factors)," ~ 0*1")),collapse="\n")
  scale<-if(row$power==1)"var" else if(row$power==.5)"sd" else "prec"
  prior<-paste0("gamma(1,.5)[",scale,"]")
  dp<-priors_for(lambda="normal(0,2)",theta=prior,psi=prior,
                 rho=sprintf("beta(%s,%s)",row$a,row$b))
  # Exact unconstrained simple-CFA setup subset of inlavaan.R at U pin.
  # No optimizer is needed for these fixed points; no post-fit carrier used.
  la<-list(model=fn("split_modifiers")(syntax),data=as.data.frame(X),
    ceq.simple=TRUE,verbose=FALSE,do.fit=FALSE,parser="old",likelihood="normal",
    test="none",meanstructure=TRUE,fixed.x=FALSE,conditional.x=FALSE,
    std.lv=FALSE,missing=if(missing)"ml" else "listwise")
  fit0<-fn("lavaan_build")("cfa",la)
  lm<-fit0@Model;ld<-fit0@Data;ss<-fit0@SampleStats;opts<-fit0@Options
  stopifnot(isTRUE(lm@meanstructure),!isTRUE(lm@conditional.x),
    identical(opts$fixed.x,FALSE),ld@ngroups==1L,ld@nlevels==1L)
  # Verify data order, including lavaan's removal of entirely missing rows.
  ov<-ld@ov.names[[1L]]
  expected<-X[rowSums(!is.na(X))>0,ov,drop=FALSE]
  stopifnot(isTRUE(all.equal(unname(ld@X[[1L]]),unname(expected),tolerance=0)))
  pt<-fn("inlavaanify_partable")(fit0@ParTable,dp,ld,opts)
  fr<-which(pt$free>0)
  stopifnot(!anyDuplicated(pt$free[fr]),identical(as.integer(pt$free[fr]),seq_along(fr)))
  if(isTRUE(lm@ceq.simple.only))stopifnot(isTRUE(all.equal(unname(lm@ceq.simple.K),diag(length(fr)),tolerance=0)))
  expected_names<-c(unlist(lapply(seq_len(q),function(j)
    paste0(factors[j],"=~y",c(3*j-1,3*j)))),
    paste0(colnames(X),"~~",colnames(X)),paste0(factors,"~~",factors),
    if(q==2L)"f1~~f2")
  actual<-pt$names[fr]
  if(q==2L && "f2~~f1"%in%actual)actual[actual=="f2~~f1"]<-"f1~~f2"
  idx<-match(expected_names,actual)
  stopifnot(!anyNA(idx),length(idx)==length(actual),!anyDuplicated(idx))
  z<-c(rep(c(.8,1.1),q),rep(-1,p),rep(0,q),if(q==2L).3)
  z<-z+row$state*.07*rep(c(1,-1),length.out=length(z))
  th<-numeric(length(z));th[idx]<-z
  map<-fn("pars_to_x_map")(pt);cache<-fn("prepare_priors_for_optim")(pt)
  x<-fn("pars_to_x")(th,pt,map)
  fm<-fn("fiml_setup")(lm,ss,ld);ml<-fn("multilevel_setup")(lm,ss,ld,fit0@Cache)
  ll<-fn("inlav_model_loglik")(x,lm,ss,ld,opts,fit0@Cache,fiml=fm,multilevel=ml)
  lp<-fn("prior_logdens_vectorized")(th,cache)
  gl<-fn("inlav_model_grad")(x,lm,ss,ld,fit0@Cache,fiml=fm,multilevel=ml)
  g<-(fn("pars_chain_rule")(gl,th,x,pt,map)+fn("prior_grad_vectorized")(th,cache))[idx]
  oracle<-as.numeric(strsplit(row$score,",",fixed=TRUE)[[1L]])
  stopifnot(length(g)==length(oracle))
  result<-data.frame(case=i,role=role,q=q,missing=missing,power=row$power,a=row$a,b=row$b,
    state=row$state,ll=ll,lp=lp,ll_gap=abs(ll-row$loglik),lp_gap=abs(lp-row$logprior),
    score_gap=max(abs(g-oracle)),score_scaled_gap=max(abs(g-oracle)/pmax(1,abs(oracle))),
    status=if(all(is.finite(c(ll,lp,g)))&&ll!=-1e40&&lp!=-1e40&&
      abs(ll-row$loglik)<=1e-8&&abs(lp-row$logprior)<=1e-8&&
      max(abs(g-oracle)/pmax(1,abs(oracle)))<=1e-8)"PASS" else "REVIEW")
  results[[i]]<-result
  maps[[i]]<-data.frame(case=i,canonical=expected_names,R_free_id=idx,working=th[idx],
                        scientific=as.numeric(x)[idx],score=g,oracle_score=oracle)
  # Preserve completed rows even if a later fixture fails.
  write.table(do.call(rbind,results),file.path(out,"results.tsv"),sep="\t",row.names=FALSE)
  write.table(do.call(rbind,maps),file.path(out,"parameter-map.tsv"),sep="\t",row.names=FALSE)
}
if(any(vapply(results,function(r)r$status!="PASS",logical(1))))quit(status=2L)
