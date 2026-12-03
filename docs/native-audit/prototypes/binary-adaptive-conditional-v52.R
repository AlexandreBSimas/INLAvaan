# Adaptive positive integration in one Student-CDF coordinate.
# All final weights are positive; the low-order rule is used only for
# local error indicators. Indicators are heuristic, not certified bounds.
# Retain unmodified fixed-rule implementation for controlled comparison.
bin52_adapt <- function(logf,center,scale,df=7,budgets=c(256L,512L,1024L,2048L),
                        tol=1e-9) {
  stopifnot(is.function(logf),is.finite(center),is.finite(scale),scale>0,
    df>3,all(is.finite(budgets)),all(budgets==floor(budgets)),
    all(diff(budgets)>0),min(budgets)>=96L,is.finite(tol),tol>0)
  low<-bin50_legendre(4L);high<-bin50_legendre(8L)
  # Center and scale moment integrands to reduce cancellation.
  base<-logf(center);ne<-1L
  if(!is.finite(base))stop("Nonfinite reference log density")
  quad<-function(a,b,r) {
    u<-a+(b-a)*r$u
    x<-qt(u,df);v<-center+scale*x
    lp<-vapply(v,logf,numeric(1));ne<<-ne+length(v)
    logw<-log(b-a)+log(r$w)+lp-base-dt(x,df,log=TRUE)+log(scale)
    if(anyNA(logw)||any(logw==Inf))stop("Invalid panel integrand")
    w<-exp(logw)
    F<-cbind(1,x,x^2,x^3)
    val<-colSums(w*F)
    if(any(!is.finite(val)))stop("Nonfinite panel moment")
    list(value=val,v=v,w=w)
  }
  panel<-function(a,b) {
    l<-quad(a,b,low);h<-quad(a,b,high)
    list(a=a,b=b,h=h,error=abs(h$value-l$value))
  }
  # Deterministic initial panels in standardized t coordinates. Include
  # tail intervals; no finite support truncation or signed correction.
  cuts<-c(0,pt(c(-6,-3,-1,0,1,3,6),df),1)
  panels<-lapply(seq_len(length(cuts)-1L),function(i)panel(cuts[i],cuts[i+1L]))
  summarize<-function(p) {
    V<-Reduce("+",lapply(p,function(a)a$h$value))
    E<-Reduce("+",lapply(p,function(a)a$error))
    if(!is.finite(V[1])||V[1]<=0)stop("Invalid integrated mass")
    xbar<-V[2]/V[1];s2<-V[3]/V[1]-xbar^2
    if(!is.finite(s2)||s2<=0)stop("Invalid integrated variance")
    # Scale all indicators by the integral mass, using centered,
    # standardized coordinate moments, not by a possibly zero odd moment.
    norm<-V[1]*pmax(1,abs(V/V[1]))
    list(values=setNames(as.numeric(c(base+log(V[1]),center+scale*xbar,
      scale*sqrt(s2),(V[4]/V[1]-3*xbar*V[3]/V[1]+2*xbar^3)/s2^1.5)),
      c("logZ","mean","sd","skew")),
      indicator=max(E/norm),norm=norm)
  }
  result<-list()
  for(budget in budgets) {
    s<-summarize(panels)
    while(ne+24L<=budget&&s$indicator>tol) {
      priority<-vapply(panels,function(a)max(a$error/s$norm),numeric(1))
      k<-which.max(priority);a<-panels[[k]];mid<-(a$a+a$b)/2
      if(mid<=a$a||mid>=a$b)stop("Unresolved panel subdivision")
      panels<-append(panels[-k],list(panel(a$a,mid),panel(mid,a$b)),after=k-1L)
      s<-summarize(panels)
    }
    stopifnot(identical(names(s$values),c("logZ","mean","sd","skew")),
      all(is.finite(s$values)))
    result[[as.character(budget)]]<-data.frame(budget=budget,evaluations=ne,
      retained_nodes=8L*length(panels),panels=length(panels),
      logZ=unname(s$values["logZ"]),mean=unname(s$values["mean"]),
      sd=unname(s$values["sd"]),skew=unname(s$values["skew"]),
      indicator=s$indicator,status=if(s$indicator<=tol)"INDICATOR_MET" else "BUDGET")
  }
  nodes<-do.call(rbind,lapply(panels,function(a)data.frame(v=a$h$v,w=a$h$w)))
  stopifnot(all(nodes$w>=0),sum(nodes$w)>0)
  nodes$w<-nodes$w/sum(nodes$w)
  list(results=do.call(rbind,result),nodes=nodes,
    panel_summary=do.call(rbind,lapply(panels,function(a)
      data.frame(lo=a$a,hi=a$b,mass=a$h$value[1],error=max(a$error)))))
}
