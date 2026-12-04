"""Independent reconstruction under default R MT/Inversion RNG; host data identity pending."""
import json
import numpy as np
from scipy.special import ndtri
from scipy.linalg import block_diag
from scipy.stats import multivariate_normal,norm

class RMT:
    def __init__(self,seed):
        for _ in range(50): seed=(69069*seed+1)&0xffffffff
        z=[]
        for _ in range(625):
            seed=(69069*seed+1)&0xffffffff; z.append(seed)
        self.s=z[1:]; self.k=624
    def u(self):
        if self.k==624:
            for i in range(624):
                v=(self.s[i]&0x80000000)|(self.s[(i+1)%624]&0x7fffffff)
                self.s[i]=self.s[(i+397)%624]^(v>>1)^((v&1)*0x9908b0df)
            self.k=0
        v=self.s[self.k]; self.k+=1
        v^=v>>11; v^=(v<<7)&0x9d2c5680; v^=(v<<15)&0xefc60000; v^=v>>18
        return v/2**32
    def n(self,n,sd=1):
        return np.array([sd*ndtri((int(2**27*self.u())+self.u())/2**27) for _ in range(n)])

# Familiar R set.seed(1); rnorm(5) rounded sanity check, not proof of host identity.
assert np.max(abs(RMT(1).n(5)-[-.6264538,.1836433,-.8356286,1.5952808,.3295078]))<5e-8
r=RMT(1202); n=17
a=r.n(n,np.sqrt(1.1)); b=.6*a+r.n(n,np.sqrt(.8)); c=-.4*a+r.n(n,np.sqrt(.9)); d=.3*b+.7*c+r.n(n,np.sqrt(1.4))
m=[]; C=[]; H=[]; logz=np.sum(norm.logpdf(a,scale=np.sqrt(1.1)))
for y,D,mu,sd,v in [(d,np.c_[b,c],[.1,-.2],[1.2,.7],1.4),(b,a[:,None],[0],[1.1],.8),(c,a[:,None],[.3],[.9],.9)]:
    mu=np.array(mu); sd=np.array(sd); P=np.diag(sd**2); V=v*np.eye(n)+D@P@D.T
    m.extend(mu+P@D.T@np.linalg.solve(V,y-D@mu)); C.append(P-P@D.T@np.linalg.solve(V,D@P))
    H.append(D.T@D/v+np.diag(1/sd**2)); logz+=multivariate_normal.logpdf(y,mean=D@mu,cov=V)
C=block_diag(*C); H=block_diag(*H)
assert np.max(abs(C@H-np.eye(4)))<1e-12
print(json.dumps(dict(scope="default R MT/Inversion reconstructed data; NOT actual R12 host data or optimizer results",names=["db","dc","ba","ca"],data=np.column_stack([a,b,c,d]).tolist(),mode=m,covariance=C.tolist(),precision=H.tolist(),log_evidence=logz,log_joint=logz-2*np.log(2*np.pi)+.5*np.linalg.slogdet(H)[1]),indent=2))
