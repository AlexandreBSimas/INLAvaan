#!/usr/bin/env python3
"""Recreate missing mediation presentation values without R; not namespace validation."""
import argparse,json,pathlib
from scipy.stats import skewnorm
from audit_w1 import Reader,SHA

def main():
 p=argparse.ArgumentParser();p.add_argument('archive',type=pathlib.Path);p.add_argument('out',type=pathlib.Path);a=p.parse_args()
 r=Reader(a.archive);assert r.sha==SHA and not a.out.exists()
 f='W1/WEB-vignettes-mediation-qmd-code_block-119/expr-0002-fit';c=r.children(f+'/scientific')
 def rows(k):
  h,v,s=r.table(c[k]);return [dict(zip(h,row)) for row in v]
 s={x['.row_id']:x for x in rows('summary')};ad={x['.row_id']:x for x in rows('approximations')}
 assert len(s)==9
 out={k:{'mean':float(s[k]['Mean']),'sd':float(s[k]['SD']),'ci95':[float(s[k]['2.5%']),float(s[k]['97.5%'])]} for k in s}
 for k in ('ab','total'):
  x=ad[k];q=skewnorm.ppf([.025,.05,.95,.975],float(x['alpha']),loc=float(x['xi']),scale=float(x['omega']))
  out[k]['ci90_independent_scipy']=q[1:3].tolist();out[k]['95_check_gap']=float(max(abs(q[[0,3]]-out[k]['ci95'])));assert out[k]['95_check_gap']<1e-10
 inline={k:f'{out[k]["mean"]:.3f}' for k in ['a','b','c','ab','total']};inline['tot']=inline.pop('total')
 inline.update({k+'_'+suf:f'{out[k]["ci95"][j]:.3f}' for k in ('c','ab') for j,suf in enumerate(('lo','hi'))})
 a.out.write_text(json.dumps({'scope':'Independent recreation from saved summary and skew-normal rows, not actual namespace recovery','summary':out,'inline':inline},indent=2)+'\n')
if __name__=='__main__':main()
