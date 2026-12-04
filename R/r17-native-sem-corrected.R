# Private experimental algorithm 3 route, no ordinary fit dispatch.
# Explicit resolved descriptor; no automatic general SEM syntax parser.
r17_sem_corrected_probe <- function(d,theta,nodes,science_names,
  gaussian=rep(0L,length(theta)),centre=matrix(integer(),0,3),roots=integer(),
  vb=TRUE,scan=0L,mode_calls=2000L,vb_calls=10000L,scan_calls=10000L,tk_calls=20000L,
  draws=512L,seed=16051){
  bad<-r16_sem_unsupported
  if(!identical(d$measure,"literal_U")||!identical(d$ids,seq_along(d$names))||
     !is.numeric(theta)||length(theta)!=length(d$names)||any(!is.finite(theta))||
     (!is.null(names(theta))&&!identical(names(theta),d$names))||
     !is.matrix(nodes)||ncol(nodes)!=4L||nrow(nodes)!=length(science_names)||
     !is.character(science_names)||anyNA(science_names)||anyDuplicated(science_names)||
     !is.matrix(centre)||ncol(centre)!=3L||any(!is.finite(centre)|centre!=floor(centre)|centre<0|centre>511)||
     any(!is.finite(roots)|roots!=floor(roots)|roots<0|roots>15)||length(gaussian)!=length(theta)||
     anyNA(gaussian)||any(!gaussian%in%c(0L,1L))||!is.logical(vb)||length(vb)!=1L||is.na(vb))
    bad("Invalid corrected SEM explicit descriptor or controls")
  storage.mode(nodes)<-"double";storage.mode(centre)<-"integer"
  ctl<-as.numeric(c(vb,scan,mode_calls,vb_calls,scan_calls,tk_calls,draws,seed))
  z<-.Call(ivc_snapshot_sem_corrected,d$X,d$mask,d$owners,d$names,d$slots,
    as.numeric(theta),d$q,d$mean_mode,ctl,as.integer(gaussian),centre,as.integer(roots),nodes,science_names)
  names(z$info)<-c("stage","status","nparam","nscience","algorithm","measure","mean_mode","scan_method",
    "mode_calls","vb_calls","vb_attempted","vb_completed","vb_partial","scan_calls","tk_calls","draws","complete_rows","support_nonpd_rows","seed",
    "joint","laplace_integral","corrected_integral","stationarity","vb_ratio","vb_j0","vb_j1","vb_residual","vb_checked","vb_solved","failed_marginal","rng")
  z$scope<-"experimental corrected SEM, explicitly supplied descriptor"
  z$source_commit<-"9142d88d1e329c09f147187fb42cf8cadb154cc8"
  z$normalized_evidence_certified<-FALSE;z$posterior_accuracy_certified<-FALSE
  if(z$status!=0L)return(z)
  a<-z$arrays;k<-length(theta);m<-length(science_names)
  mat<-function(x,n,p,rn=NULL,cn=NULL)matrix(x,n,p,byrow=TRUE,dimnames=list(rn,cn))
  names(a)<-c("mode","working_covariance","negative_hessian","vb_shift","sn","diagnostics","scan_height","scan_width","working_draws","scientific_draws","scientific_summary","common_row_covariance","summary_provenance","all_defined_covariance")
  names(a$mode)<-names(a$vb_shift)<-d$names
  for(n in c("working_covariance","negative_hessian"))a[[n]]<-mat(a[[n]],k,k,d$names,d$names)
  a$sn<-mat(a$sn,k,3L,d$names,c("xi","omega","alpha"))
  a$diagnostics<-mat(a$diagnostics,k,4L,d$names,c("method","bend","nmad","tail_mass"))
  for(n in c("scan_height","scan_width"))if(length(a[[n]]))a[[n]]<-mat(a[[n]],k,21L,d$names,as.character(seq(-4,4,length.out=21L)))
  a$working_draws<-mat(a$working_draws,draws,k,NULL,d$names)
  a$scientific_draws<-mat(a$scientific_draws,draws,m,NULL,science_names)
  a$scientific_summary<-mat(a$scientific_summary,m,5L,science_names,c("mean","sd","median","q025","q975"))
  a$summary_provenance<-mat(a$summary_provenance,m,2L,science_names,c("kind","defined_count"))
  for(n in c("common_row_covariance","all_defined_covariance"))a[[n]]<-mat(a[[n]],m,m,science_names,science_names)
  z$validity<-mat(z$validity,draws,m,NULL,science_names)==1L
  z$support<-z$support==1L
  stopifnot(identical(z$validity,is.finite(a$scientific_draws)),all(colSums(z$validity)==a$summary_provenance[,"defined_count"]))
  z$arrays<-a;z
}
