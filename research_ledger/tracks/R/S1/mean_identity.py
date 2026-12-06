import numpy as np
rng=np.random.default_rng(60201)
llmax=gmax=0.
for i in range(100):
    p=(2,3,9,11)[i%4]; n=(17,75,301,1000)[i%4]
    A=rng.normal(size=(p,p)); C=A@A.T+np.eye(p)
    B=rng.normal(size=(p,p)); S=B@B.T/p+np.eye(p)*.2
    P=np.linalg.inv(C); ld=np.linalg.slogdet(C)[1]
    old=-.5*n*(p*np.log(2*np.pi)+ld+np.sum(P*S))+.5*ld+.5*p*np.log(2*np.pi/n)
    new=-.5*(n-1)*(p*np.log(2*np.pi)+ld+np.sum(P*(S*n/(n-1))))-.5*p*np.log(n)
    g1=.5*n*(P@S@P-P)+.5*P
    g2=.5*(n-1)*(P@(S*n/(n-1))@P-P)
    llmax=max(llmax,abs(old-new)/max(1,abs(old)))
    gmax=max(gmax,np.max(np.abs(g1-g2))/max(1,np.max(np.abs(g1))))
print(f'cases=100 max_scaled_loglik_gap={llmax:.17g} max_scaled_covariance_score_gap={gmax:.17g}')
assert llmax<1e-12 and gmax<1e-12
