#!/usr/bin/env python3
"""Private W1 exact-byte portable reader and independent bounded Gaussian target audit.
Requires numpy/scipy. Never executes R or certifies posterior accuracy/normalization.
"""
import argparse,csv,io,json,hashlib,zipfile,pathlib
import numpy as np
from scipy.special import gammaln,betaln,log_ndtr
from scipy.linalg import solve_triangular
SHA='01d56d845c4c0c5e2c0f267870cf2c77ee6758e5bb2aecde8a7f3e1537969aa2'
PIN='8fcb845eadd12f62583d49e241dcd39152c3bdf2'
LOCK='fff59840ee530f7fbe805af2bde443df8202e585'
def hashb(b):return hashlib.sha256(b).hexdigest()
class Reader:
 def __init__(self,path):
  self.z=zipfile.ZipFile(path); self.names=set(self.z.namelist()); self.sha=hashb(path.read_bytes())
  assert len(self.names)==len(self.z.namelist()) and self.z.testzip() is None
  assert all(not pathlib.PurePosixPath(n).is_absolute() and '..' not in pathlib.PurePosixPath(n).parts and '\\' not in n for n in self.names)
  manifest=[l.split('  ',1) for l in self.z.read('SHA256SUMS').decode().splitlines()]
  self.manifest={n:h for h,n in manifest}; assert len(self.manifest)==len(manifest) and set(self.manifest)|{'SHA256SUMS'}==self.names
  assert all(hashb(self.z.read(n))==h for n,h in self.manifest.items())
  self.source=json.loads(self.z.read('source.json')); self.status=json.loads(self.z.read('status.json'))
  assert self.source['upstream']==PIN and self.source['engine_lock']==LOCK and len(self.source['vendor'])==13
 def tsv(self,p):return list(csv.reader(io.StringIO(self.z.read(p).decode()),delimiter='\t',escapechar='\\'))
 def children(self,p):return {r[1]:p+'/item-%04d'%int(r[0]) for r in self.tsv(p+'/children.tsv')[1:]}
 def table(self,p):
  sc=self.tsv(p+'/schema.tsv'); v=self.tsv(p+'/values.tsv'); s=self.tsv(p+'/status.tsv')
  names=[r[0] for r in sc[1:]]
  assert v[0]==s[0]==names and len(v)==len(s) and all(len(r)==len(names) for r in v+s),p
  assert all(x in ('OK','NA','NaN','+Inf','-Inf') for r in s[1:] for x in r),p
  return names,v[1:],s[1:]
 def vector(self,p,typ=float):
  n,v,s=self.table(p);i=n.index('value');return [typ(r[i]) if q[i]=='OK' else (None if typ==str else np.nan if q[i] in ('NA','NaN') else float(q[i].replace('Inf','inf'))) for r,q in zip(v,s)]
 def matrix(self,p,typ=float):
  n,v,s=self.table(p);return np.array([[typ(x) if y=='OK' else np.nan for x,y in zip(r[1:],q[1:])] for r,q in zip(v,s)]),n[1:],[r[0] for r in v]
 def scalar(self,p,typ=float):
  a=self.vector(p,typ); assert len(a)==1;return a[0]
 def vectors(self,p,typ=float):return {n:self.vector(s,typ) for n,s in self.children(p).items() if s+'/values.tsv' in self.names and 'value' in self.tsv(s+'/values.tsv')[0]}

def audit(r):
 assert r.sha==SHA and all(r.status['codes'].get(k)==0 for k in ['dependency-preflight','build','install','capture'])
 assert hashb(r.z.read('capture.R'))==r.source['capture_sha256']
 schema_paths=sorted(n.removesuffix('/schema.tsv') for n in r.names if n.endswith('/schema.tsv'))
 for p in schema_paths:r.table(p)
 cases={'home':'WEB-README-Rmd-code_block-56','cfa':'WEB-vignettes-articles-cfa-qmd-code_block-26','equality':'WEB-vignettes-articles-eqcon-qmd-code_block-20','mediation':'WEB-vignettes-mediation-qmd-code_block-119'}
 assert {row[0] for row in r.tsv('W1/case-status.tsv')[1:]}==set(cases)
 assert all(row[1]=='COMPLETE_CAPTURE_PENDING_SCIENTIFIC_REVIEW' for row in r.tsv('W1/case-status.tsv')[1:])
 report={'archive_sha256':r.sha,'source':PIN,'engine':LOCK,'portable_tables':len(schema_paths),'cases':{},'scientific_acceptance':False,'redistribution':'PRIVATE_ONLY'}
 for case,chunk in cases.items():
  fit=[n.removesuffix('/private-fit.rds') for n in r.names if n.startswith('W1/'+chunk+'/') and n.endswith('/private-fit.rds')];assert len(fit)==1;f=fit[0]
  C=lambda name:r.children(f+'/'+name)
  pt=r.vectors(f+'/resolved-partable',str);mp=r.vectors(f+'/parameter-map',lambda x:int(x=='TRUE') if x in ('TRUE','FALSE') else int(x)); pc=r.vectors(f+'/resolved-prior-cache',str); opts=r.vectors(f+'/fit-time-lavaan-options',str)
  X,ov,_=r.matrix(f+'/private-fitted-data-01'); mask,masknames,_=r.matrix(f+'/missing-mask-01',lambda x:x=='TRUE');assert ov==masknames and np.array_equal(mask,np.isfinite(X)) and np.all(mask)
  n,p=X.shape; free=np.array(pt['free'],int);fr=np.array(mp['free_rows'],int)-1;pk=np.array(mp['packed_rows'],int)-1;ids=free[pk]; assert np.array_equal(ids,np.arange(1,len(pk)+1))
  parnames=[pt['names'][i] for i in pk]; w=C('working'); S,snames,srows=r.matrix(w['covariance']);assert snames==srows==parnames
  theta=np.array(r.vector(w['mode']));k=len(theta);H,hn,hr=r.matrix(f+'/negative-Hessian-score-FD');assert hn==hr==parnames
  packed=C('equality-packing'); eq=r.scalar(packed['packed'],str)=='TRUE'; K=r.matrix(packed['K'])[0] if eq else np.eye(k)
  assert K.shape==(len(fr),k) and np.array_equal(K@np.arange(1,k+1),free[fr])
  qnames=list(dict.fromkeys(pt['lhs'][i] for i,op in enumerate(pt['op']) if op=='=~')); q=len(qnames)
  fixedx=opts['fixed.x']==['TRUE'];mean=opts['meanstructure']==['TRUE'];assert opts['conditional.x']==['FALSE'] and opts['missing']==['listwise'] and opts['estimator']==['ML']
  exp=np.array(mp['exp_rows'],int)-1;tanh=np.array(mp['tanh_rows'],int)-1;assert not mp['other_rows']
  cov=np.array(mp['cov_rows'],int)-1;v1=np.array(mp['cov_var1'],int)-1;v2=np.array(mp['cov_var2'],int)-1
  rawstart=np.array(pt['parstart'],float)
  def evaluate(z):
   unpack=K@z;raw=rawstart.copy();raw[fr]=unpack;x=raw.copy();x[exp]=np.exp(x[exp]);x[tanh]=np.tanh(x[tanh]);x[cov]*=np.sqrt(x[v1]*x[v2]);priorz=z.copy()
   if case=='mediation':
    ix={nm:i for i,nm in enumerate(pt['names'])}; im=ix['M~1'];iy=ix['Y~1'];mx=x[ix['X~1']]
    x[iy]-=x[ix['c']]*mx+x[ix['b']]*x[im];x[im]-=x[ix['a']]*mx;priorz[free[iy]-1]=x[iy];priorz[free[im]-1]=x[im]
   lp=0.
   for j,tr,typ,a,b,c in zip(pc['free_id'],pc['trans_type'],pc['prior_type'],pc['p1'],pc['p2'],pc['power']):
    t=priorz[int(j)-1];tr=int(tr);typ=int(typ);a,b,c=map(float,(a,b,c));u=t;lj=0.
    if tr==1:u=np.exp(c*t);lj=c*t+np.log(abs(c))
    if tr==2:rho=np.tanh(t);u=(1-1e-6)*rho;lj=np.log((1-1e-6)*(1-rho*rho))
    if typ==1: val=-.5*((u-a)/b)**2-np.log(b)-.5*np.log(2*np.pi)-(log_ndtr(a/b) if tr==1 else 0.)
    elif typ==2:val=a*np.log(b)-gammaln(a)+(a-1)*np.log(u)-b*u
    elif typ==3:y=(u+1)/2;val=(a-1)*np.log(y)+(b-1)*np.log1p(-y)-betaln(a,b)-.69314718
    else:raise ValueError('prior family')
    lp+=val+lj
   # Construct explicit implied moments from the exact full row map.
   if q:
    A=np.zeros((p,q));B=np.zeros((q,q));P=np.zeros((q,q));T=np.zeros((p,p));alpha=np.zeros(q);nu=np.zeros(p)
    for i,(l,op,h) in enumerate(zip(pt['lhs'],pt['op'],pt['rhs'])):
     val=x[i]
     if op=='=~':A[ov.index(h),qnames.index(l)]=val
     elif op=='~':B[qnames.index(l),qnames.index(h)]=val
     elif op=='~~':
      M,vs=(P,qnames) if l in qnames else (T,ov);a,b=vs.index(l),vs.index(h);M[a,b]=M[b,a]=val
     elif op=='~1':
      if l in qnames:alpha[qnames.index(l)]=val
      else:nu[ov.index(l)]=val
     else:raise ValueError(op)
    A=A@np.linalg.solve(np.eye(q)-B,np.eye(q));mu=nu+A@alpha;Sigma=A@P@A.T+T
   else:
    B=np.zeros((p,p));T=np.zeros((p,p));nu=np.zeros(p)
    for i,(l,op,h) in enumerate(zip(pt['lhs'],pt['op'],pt['rhs'])):
     if op=='~':B[ov.index(l),ov.index(h)]=x[i]
     elif op=='~~':a,b=ov.index(l),ov.index(h);T[a,b]=T[b,a]=x[i]
     elif op=='~1':nu[ov.index(l)]=x[i]
     else:assert op==':='
    A=np.linalg.solve(np.eye(p)-B,np.eye(p));mu=A@nu;Sigma=A@T@A.T
   def ll_normal(Y,m,V):
    L=np.linalg.cholesky(V);e=solve_triangular(L,(Y-m).T,lower=True);return -.5*(len(Y)*(len(m)*np.log(2*np.pi)+2*np.log(np.diag(L)).sum())+np.sum(e*e))
   ll=ll_normal(X,mu if mean else X.mean(axis=0),Sigma)
   if not mean:ll+=.5*np.linalg.slogdet(Sigma)[1]+p/2*np.log(2*np.pi/n)
   if fixedx:
    ex=[ov.index('X')];ll-=ll_normal(X[:,ex],mu[ex],Sigma[np.ix_(ex,ex)])
   return ll,lp,x[pk],unpack
  c={'fit_path':f,'n':n,'p':p,'q':q,'working_ids':parnames,'observation_order':ov,'latent_order':qnames,'meanstructure':mean,'fixed_x':fixedx,'std_lv':opts['std.lv']==['TRUE'],'equality_packed':eq,'centred':case=='mediation','raw_mloglik':r.scalar(C('evidence')['raw_mloglik']),'cov_min_eigen':float(np.linalg.eigvalsh(S).min()),'H_sym_min_eigen':float(np.linalg.eigvalsh((H+H.T)/2).min()),'H_cov_gap':float(np.max(abs(H@S-np.eye(k)))),'points':[]}
  for label,pp in C('target-evaluations').items():
   t=r.children(pp);z=np.array(r.vector(t['theta']));refscore=np.array(r.vector(t['score']));ll,lp,x,unpack=evaluate(z);rl=r.scalar(t['loglik']);rp=r.scalar(t['raw_prior']);rj=r.scalar(t['joint']);rx=np.array(r.vector(t['scientific']));ru=np.array(r.vector(t['unpacked']));assert r.scalar(t['status'],str)=='FINITE'
   def j(z):return sum(evaluate(z)[:2])
   g=[]
   for i in range(k):
    h=1e-4*max(1,abs(z[i]));d=np.zeros(k);d[i]=h
    g.append((j(z-2*d)-8*j(z-d)+8*j(z+d)-j(z+2*d))/(12*h))
   rr={'point':label,'ll_gap':abs(ll-rl),'prior_gap':abs(lp-rp),'joint_decomposition_gap':abs(rl+rp-rj),'scientific_gap':float(np.max(abs(x-rx))),'unpacked_gap':float(np.max(abs(unpack-ru))),'scaled_score_FD_gap':float(np.max(abs(np.array(g)-refscore)/np.maximum(1,abs(refscore))))}
   c['points'].append(rr)
  report['cases'][case]=c
 # Scope-specific data-derived checks; no general parity assertion.
 report['all_value_gates_pass']=all(c['cov_min_eigen']>0 and c['H_sym_min_eigen']>0 and c['H_cov_gap']<1e-6 and all(max(p['ll_gap'],p['prior_gap'],p['joint_decomposition_gap'],p['scientific_gap'],p['unpacked_gap'])<1e-8 and p['scaled_score_FD_gap']<1e-6 for p in c['points']) for c in report['cases'].values())
 med='W1/WEB-vignettes-mediation-qmd-code_block-138/expr-0001-result'; report['mediation_presentation_columns']=r.table(med)[0];report['mediation_presentation_status']='REVIEW_MISSING_INTERVAL_COLUMNS'
 return report

def main():
 p=argparse.ArgumentParser();p.add_argument('archive',type=pathlib.Path);p.add_argument('out',type=pathlib.Path);p.add_argument('--authorize-private',action='store_true');a=p.parse_args();assert a.authorize_private and not a.out.exists()
 r=Reader(a.archive)
 if not r.status['processes_exit_zero']:print('REVIEW: capture refused');return 2
 result=audit(r);a.out.mkdir();b=(json.dumps(result,indent=2)+'\n').encode();(a.out/'audit.json').write_bytes(b)
 # Private copy of portable payload, no RDS. Keep original archive intact. 
 selected=sorted(n for n in r.names if n.startswith('W1/') and not n.endswith('.rds'))+['source.json','status.json','installed-files.json','built-package.sha256']
 with zipfile.ZipFile(a.out/'R15-W1-private-portable.zip','w',zipfile.ZIP_DEFLATED) as z:
  manifest=[]
  for n in selected:
   data=r.z.read(n);z.writestr(n,data);manifest.append(hashb(data)+'  '+n+'\n')
  z.writestr('EXPORT_RECEIPT.json',b);manifest.append(hashb(b)+'  EXPORT_RECEIPT.json\n');z.writestr('SHA256SUMS',''.join(manifest))
 print(json.dumps(result,indent=2));return 0 if result['all_value_gates_pass'] else 2
if __name__=='__main__':raise SystemExit(main())
