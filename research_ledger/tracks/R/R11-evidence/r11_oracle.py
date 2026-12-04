import json
import numpy as np
from scipy.stats import norm, multivariate_normal
x = np.array([[1,1,2],[-1,-.2,-1],[2,.8,1.2],[0,.3,-.4],[.5,-.7,.2],[-2,-1.1,-.4],[1.4,1.2,1.7],[-.4,.5,.9]], dtype=float)
mu = np.array([.2,-.3,0.]); sd = np.array([1.3,.8,1.1]); var=np.array([1.2,.7,1.5])
core_mode=np.array([.48597797762586031,.29085122004265385,.48032628998449228])
core_cov=np.array([[.054755083243463405,0,0],[0,.31627515824813252,-.14245509277396801],[0,-.14245509277396801,.17437967412767735]])
mode=np.zeros(3); cov=np.zeros((3,3)); lz=norm.logpdf(x[:,0],scale=np.sqrt(var[0])).sum()
for j,pa,ids in [(1,[0],[0]),(2,[1,0],[1,2])]:
    D=x[:,pa];P=np.diag(sd[ids]**2);V=var[j]*np.eye(len(x))+D@P@D.T
    gain=np.linalg.solve(V,D@P).T
    mode[ids]=mu[ids]+gain@(x[:,j]-D@mu[ids]);cov[np.ix_(ids,ids)]=P-gain@D@P
    lz+=multivariate_normal.logpdf(x[:,j],mean=D@mu[ids],cov=V)
def residual(b):
    e=x-np.column_stack([np.zeros(len(x)),b[0]*x[:,0],b[1]*x[:,1]+b[2]*x[:,0]])
    return norm.logpdf(e,scale=np.sqrt(var)).sum()+norm.logpdf(b,mu,sd).sum()
def joint(b):
    B=np.array([[0,0,0],[b[0],0,0],[b[2],b[1],0]])
    A=np.linalg.solve(np.eye(3)-B,np.eye(3));S=A@np.diag(var)@A.T
    return multivariate_normal.logpdf(x,cov=S).sum()+norm.logpdf(b,mu,sd).sum()
rng=np.random.default_rng(20261204); states=np.vstack([core_mode,np.zeros(3),mu,rng.normal(size=(12,3))]);
gaps=[abs(residual(b)-joint(b)) for b in states]
result={'scope':'independent analytic/data-space arithmetic only; not R execution or new native execution','states':len(states),'max_residual_joint_gap':max(gaps),'max_mode_gap':float(np.max(abs(mode-core_mode))),'max_cov_gap':float(np.max(abs(cov-core_cov))),'log_joint_gap':abs(residual(core_mode)-(-34.306543037004353)),'log_evidence_gap':abs(lz-(-34.680399026977376)),'mode':mode.tolist(),'cov':cov.tolist(),'log_evidence':float(lz),'log_joint':float(residual(mode))}
assert max(result[k] for k in ('max_residual_joint_gap','max_mode_gap','max_cov_gap','log_joint_gap','log_evidence_gap'))<1e-10
print(json.dumps(result,indent=2))
