from decode import *
from scipy.special import ndtr,log_ndtr
from scipy.optimize import brentq
from pathlib import Path
H='b0157eae5f33bf2f00d419715a114b5721e5972af0b80f918af248b3f5befacc'
def tsv(z,n):return list(csv.reader(io.StringIO(z.read(n).decode()),delimiter='\t'))
def num(rows):return np.array([[float(v) if v!='NA' else np.nan for v in r] for r in rows])
def gap(a,b):
 assert a.shape==b.shape and np.array_equal(np.isnan(a),np.isnan(b));return float(np.max(np.abs(a[np.isfinite(a)]-b[np.isfinite(b)])))
def hx(x):return float(x).hex()
def audit(path):
 assert hashlib.sha256(path.read_bytes()).hexdigest()==H
 with zipfile.ZipFile(path) as z:
  assert z.testzip() is None; names=z.namelist(); m=[r.split('  ',1) for r in z.read('SHA256SUMS').decode().splitlines()];assert len(m)==81==len(set(n for h,n in m));assert set(names)=={n for h,n in m}|{'SHA256SUMS'};assert all(hashlib.sha256(z.read(n)).hexdigest()==h for h,n in m)
  b=z.read('FIML/controlled-nonlinear.rds');assert len(b)==112990 and hashlib.sha256(b).hexdigest()=='ca466d9ece8991cc78461416ad2bd00c8c4b565b42c174eb34278464421d611d';r=Reader(b);d=r.read().named();assert len(d)==6
  ids=tsv(z,'FIML/scientific-identities.tsv');idx={row[2]:int(row[1])-1 for row in ids[1:]};draws=num([row[1:] for row in tsv(z,'FIML/controlled-partable-draws.tsv')[1:]])
  res=[]
  for j,(name,x) in enumerate(d.items(),1):
   s=x.named(); fit=s['fit'].named();emp=s['empirical'].named();assert len(s['draws'].arr())==1000 and s['n_valid'].arr()[0]==1000 and s['constant'].arr()[0]==0;stem=f'FIML/nonlinear-{j:03d}';assert z.read(stem+'-id.txt').decode().strip()==name
   par=fit['sn_params'].arr();f=fit['summary'].arr();e=emp['summary'].arr();p=fit['pdf_data'].named();q=emp['pdf_data'].named();g=np.column_stack([p['x'].arr(),p['y'].arr()]);k=np.column_stack([q['x'].arr(),q['y'].arr()]);assert g.shape==(200,2) and k.shape==(512,2);v=s['draws'].arr();assert np.all(np.isfinite(v))
   st=num([row[1:] for row in tsv(z,stem+'-summary.tsv')[1:]]);pt=num([row[1:] for row in tsv(z,stem+'-sn.tsv')[1:]]).ravel();gt=num([row[1:] for row in tsv(z,stem+'-fit-density.tsv')[1:]]);kt=num([row[1:] for row in tsv(z,stem+'-empirical-density.tsv')[1:]])
   errs={'draws':gap(v,draws[:,idx[name]]),'sn_params':gap(par,pt),'summary':gap(np.stack([f,e]),st),'fitted_grid':gap(g,gt),'empirical_grid':gap(k,kt)};assert max(errs.values())<1e-12
   xi,omega,alpha=par[:3];lo,hi=g[0,0],g[-1,0];assert lo==f[0]-4*f[1] and hi==f[0]+4*f[1];u=brentq(lambda u:-u+alpha*np.exp(-.5*(alpha*u)**2-.5*np.log(2*np.pi)-log_ndtr(alpha*u)),(lo-xi)/omega,(hi-xi)/omega,xtol=1e-14);mode=xi+omega*u;zz=(g[:,0]-xi)/omega;dens=2/omega*np.exp(-.5*zz**2)/np.sqrt(2*np.pi)*ndtr(alpha*zz);assert gap(dens,g[:,1])<1e-12
   res.append({'row':name,'decimal_gaps':errs,'params_bitwise_different':int(np.sum(par[:3]!=pt[:3])),'mode_saved_vs_stationary_abs':abs(f[-1]-mode),'endpoint_decimal_gap':max(abs(lo-gt[0,0]),abs(hi-gt[-1,0])),'density_recomputed_gap':gap(dens,g[:,1]),'interval_exact':True,'sample_sha256_little_endian':hashlib.sha256(v.astype('<f8').tobytes()).hexdigest()})
  return res
if __name__=='__main__':
 res=audit(Path(sys.argv[1]));print(json.dumps(res,indent=2));print('PASS: exact restricted XDR decode, six original decimal crosswalks; no R runtime')
