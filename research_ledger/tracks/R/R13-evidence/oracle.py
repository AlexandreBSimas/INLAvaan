import json
import numpy as np
from scipy.special import betaln, betainc, gammaln
from scipy.stats import multivariate_normal
from scipy.integrate import quad

S = 1 - 1e-6
L2 = 0.69314718  # literal at pinned upstream, not log(2)

def data(q, missing):
    p = 3*q
    y = np.array([[((17*(i+1)+11*(j+1)+7*(i+1)*(j+1)) % 37-18)/10
                   for j in range(p)] for i in range(24)])
    if missing:
        for i in range(24):
            for j in range(p):
                if (i+1)%11==0 or ((i+1)+3*(j+1))%13==0:
                    y[i,j]=np.nan
    return y

def eval_target(t, q, missing, power, a, b, upstream=True):
    p=3*q; k=2*q; y=data(q,missing)
    load=np.ones(p); load[np.arange(p)%3!=0]=t[:k]
    v=np.exp(t[k:k+p]); f=np.exp(t[k+p:k+p+q]); group=np.arange(p)//3
    A=np.zeros((p,q)); A[np.arange(p),group]=load
    P=np.diag(f); rho=np.tanh(t[-1]) if q==2 else 0.
    if q==2: P[0,1]=P[1,0]=rho*np.sqrt(f[0]*f[1])
    C=A@P@A.T+np.diag(v)
    W=np.zeros_like(C); ll=0.
    for row in y:
        idx=np.flatnonzero(np.isfinite(row))
        if not len(idx): continue
        V=C[np.ix_(idx,idx)]; K=np.linalg.inv(V); z=row[idx]
        ll+=multivariate_normal.logpdf(z,cov=V)
        x=K@z; W[np.ix_(idx,idx)]+=.5*(np.outer(x,x)-K)
    g=np.zeros(len(t)); g[:k]=(2*W@A@P)[np.arange(p),group][np.arange(p)%3!=0]
    g[k:k+p]=v*np.diag(W); Z=A.T@W@A
    g[k+p:k+p+q]=np.sum(Z*P,axis=1)
    if q==2: g[-1]=2*Z[0,1]*np.sqrt(f[0]*f[1])*(1-rho*rho)
    prior=np.sum(-.5*(t[:k]/2)**2-np.log(2)-.5*np.log(2*np.pi))
    g[:k]-=t[:k]/4
    z=t[k:k+p+q]; u=np.exp(power*z)
    prior+=np.sum(np.log(.5)+power*z-.5*u+np.log(abs(power)))
    g[k:k+p+q]+=power*(1-.5*u)
    if q==2:
        scale=S if upstream else 1.; log2=L2 if upstream else np.log(2)
        x=scale*rho; w=(x+1)/2
        prior+=(a-1)*np.log(w)+(b-1)*np.log1p(-w)-betaln(a,b)-log2+np.log(scale*(1-rho*rho))
        g[-1]+=((a-1)/(x+1)-(b-1)/(1-x))*scale*(1-rho*rho)-2*rho
    return ll,prior,g

rows=[]; max_fd=0.; uniform_delta=[]; nonuniform=[]
for q in (1,2):
    for missing in (False,True):
        for power in (1.,.5,-1.):
            for a,b in ([(1,1)] if q==1 else [(1,1),(2,3)]):
                t=np.r_[np.tile([.8,1.1],q),np.full(3*q,-1.),np.zeros(q),[.3] if q==2 else []]
                for state in (0,1):
                    z=t+state*.07*np.resize([1.,-1.],len(t))
                    ll,lp,g=eval_target(z,q,missing,power,a,b)
                    h=1e-5; fd=[]
                    for i in range(len(z)):
                        e=np.zeros_like(z);e[i]=h
                        fd.append((sum(eval_target(z+e,q,missing,power,a,b)[:2])-sum(eval_target(z-e,q,missing,power,a,b)[:2]))/(2*h))
                    gap=float(np.max(np.abs(np.array(fd)-g)));max_fd=max(max_fd,gap)
                    ll0,lp0,g0=eval_target(z,q,missing,power,a,b,False)
                    if q==2:
                        (uniform_delta if a==b==1 else nonuniform).append(lp-lp0)
                    rows.append(dict(q=q,missing=missing,power=power,a=a,b=b,state=state,loglik=ll,logprior=lp,score=g.tolist(),fd_gap=gap,prior_delta=lp-lp0))
# Independent integration in actual scientific rho, not the shrunken prior coordinate.
masses={}
for a,b in [(1,1),(2,3),(0.5,0.5)]:
    def f(r):
        w=(S*r+1)/2
        return np.exp((a-1)*np.log(w)+(b-1)*np.log1p(-w)-betaln(a,b)-L2)*S
    mass,err=quad(f,-1,1,epsabs=1e-11,epsrel=1e-11,limit=200)
    expected=np.exp(np.log(2)-L2)*(betainc(a,b,(1+S)/2)-betainc(a,b,(1-S)/2))
    masses[f'{a},{b}']={'mass':mass,'expected':expected,'error':abs(mass-expected)}
# Historical precision graph versus covariance graph: missing edge (3,2).
L=np.diag([3.,2.,1.]);L[1,0]=.7;L[2,0]=-.8;L[2,1]=-L[2,0]*L[1,0]/L[1,1]
Q=L@L.T;V=np.linalg.inv(Q)
cor=lambda A: A/np.sqrt(np.outer(np.diag(A),np.diag(A)))
result=dict(scope='independent mathematical fixture only; no R or CORE fitting',states=len(rows),max_fd_gap=max_fd,uniform_delta_min=min(uniform_delta),uniform_delta_max=max(uniform_delta),uniform_exact=float(np.log(S)+np.log(2)-L2),nonuniform_delta_range=[min(nonuniform),max(nonuniform)],masses=masses,precision_missing_edge=float(Q[2,1]),historical_correlation_at_missing_edge=float(cor(V)[2,1]),covariance_graph_correlation_at_missing_edge=float(cor(Q)[2,1]),rows=rows)
assert max_fd<1e-6
assert max(abs(np.array(uniform_delta)-result['uniform_exact']))<1e-12
assert max(x['error'] for x in masses.values())<1e-9
print(json.dumps(result,indent=2))
