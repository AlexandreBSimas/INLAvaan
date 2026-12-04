import json
import numpy as np
from scipy.integrate import quad
from scipy.stats import norm, gamma, multivariate_normal
from scipy.special import ndtr

# Independent normalization of theta=log(v), u=v**power, using the
# transformed density, not package code. Bounds chosen by u quantiles.
errors = {}
for power in (1., .5, -1.):
    for family in ('gamma', 'normal'):
        if family == 'gamma':
            dist = gamma(a=3., scale=.5)
            lo, hi = dist.ppf([1e-12, 1-1e-12])
            def f(u): return dist.pdf(u)
        else:
            dist = norm(loc=1., scale=.5)
            mass = ndtr(2.)
            lo, hi = dist.ppf(dist.cdf(0.) + mass*np.array([1e-12,1-1e-12]))
            def f(u): return dist.pdf(u)/mass
        bounds = sorted([np.log(lo)/power, np.log(hi)/power])
        val, err = quad(lambda t: f(np.exp(power*t))*abs(power)*np.exp(power*t), *bounds, epsabs=1e-11, epsrel=1e-11)
        errors[f'{family}:{power}'] = {'mass':val,'quadrature_error':err,'abs_error_from_truncated_mass':abs(val-(1-2e-12))}
# Four-node diamond, explicitly nonzero intercepts and varying disturbances.
rng=np.random.default_rng(1212)
X=rng.normal(size=(17,4))
max_gap=0.
for _ in range(30):
    a,b,c,d=rng.normal(scale=.6,size=4)
    B=np.array([[0,0,0,0],[a,0,0,0],[b,0,0,0],[0,c,d,0]])
    alpha=rng.normal(size=4); v=np.exp(rng.normal(scale=.6,size=4))
    A=np.linalg.solve(np.eye(4)-B,np.eye(4))
    ll=multivariate_normal.logpdf(X,mean=A@alpha,cov=A@np.diag(v)@A.T).sum()
    res=X@(np.eye(4)-B).T-alpha
    fac=norm.logpdf(res,scale=np.sqrt(v)).sum()
    max_gap=max(max_gap,abs(ll-fac))
assert max_gap<1e-10
assert max(z['abs_error_from_truncated_mass'] for z in errors.values())<1e-9
print(json.dumps({'scope':'independent arithmetic; not R or native execution','prior_normalizers':errors,'states':30,'max_joint_residual_gap':max_gap},indent=2))
