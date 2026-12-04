#!/usr/bin/env python3
"""Verify private W1 return and copy portable arrays, never promote scientific acceptance."""
import argparse, csv, hashlib, io, json, pathlib, zipfile
U='8fcb845eadd12f62583d49e241dcd39152c3bdf2'
LOCK='fff59840ee530f7fbe805af2bde443df8202e585'
CAPTURES={'a7003881a9e98dd10c760067c21b1aee9febd2f3','8ebd30b7a25d75ecc7e7ac83f1082b7650e72b0f'}
CASES={'cfa':'WEB-vignettes-articles-cfa-qmd-code_block-26','home':'WEB-README-Rmd-code_block-56','equality':'WEB-vignettes-articles-eqcon-qmd-code_block-20','mediation':'WEB-vignettes-mediation-qmd-code_block-119'}
def digest(b):return hashlib.sha256(b).hexdigest()
def table(b):return list(csv.reader(io.StringIO(b.decode('utf-8')),delimiter='\t',escapechar='\\'))
def main():
    p=argparse.ArgumentParser();p.add_argument('archive',type=pathlib.Path);p.add_argument('out',type=pathlib.Path);p.add_argument('--authorize-private',action='store_true');a=p.parse_args()
    if not a.authorize_private:p.error('private evidence handling approval required')
    if a.out.exists():p.error('fresh output required')
    with zipfile.ZipFile(a.archive) as z:
        names=z.namelist()
        if len(names)!=len(set(names)) or any(pathlib.PurePosixPath(n).is_absolute() or '..' in pathlib.PurePosixPath(n).parts or '\\' in n for n in names):raise ValueError('unsafe or duplicate members')
        pairs=[x.split('  ',1) for x in z.read('SHA256SUMS').decode().splitlines()]
        if len(pairs)!=len({n for h,n in pairs}) or {n for h,n in pairs}|{'SHA256SUMS'}!=set(names):raise ValueError('manifest coverage')
        for h,n in pairs:
            with z.open(n) as f:
                m=hashlib.sha256()
                for b in iter(lambda:f.read(1048576),b''):m.update(b)
                if m.hexdigest()!=h:raise ValueError('hash mismatch '+n)
        source=json.loads(z.read('source.json'));status=json.loads(z.read('status.json'))
        if source['upstream']!=U or source['engine_lock']!=LOCK or source['capture_source'] not in CAPTURES or status['capture_source']!=source['capture_source'] or status['upstream']!=U or len(source['vendor'])!=13:raise ValueError('source identity mismatch')
        if not status['processes_exit_zero'] or any(status['codes'].get(k)!=0 for k in ('dependency-preflight','build','install','capture')):
            print(json.dumps({'status':'REVIEW_NO_COMPLETE_REFERENCE_CAPTURE','source':source['upstream'],'codes':status['codes'],'archive_sha256':digest(a.archive.read_bytes())},indent=2));return 2
        rows=table(z.read('W1/case-status.tsv'));records=[dict(zip(rows[0],r)) for r in rows[1:]]
        if len(records)!=4 or {x['case'] for x in records}!=set(CASES) or any(x['status']!='COMPLETE_CAPTURE_PENDING_SCIENTIFIC_REVIEW' for x in records):raise ValueError('case completion missing')
        fits={}
        for case,chunk in CASES.items():
            pref='W1/'+chunk+'/'
            paths=[n.removesuffix('/private-fit.rds') for n in names if n.startswith(pref) and n.endswith('/private-fit.rds')]
            if len(paths)!=1:raise ValueError('unique fit not captured: '+case)
            fit=paths[0];members=[n for n in names if n.startswith(fit+'/')]
            required=['working','resolved-partable','resolved-prior-cache','parameter-map','equality-packing','fit-time-lavaan-options','inference-settings','target-evaluations','negative-Hessian-score-FD','scientific','evidence','diagnostics','data-layout','private-fitted-data-01','missing-mask-01']
            if any(not any(n.startswith(fit+'/'+d+'/') for n in members) for d in required):raise ValueError('required portable field missing: '+case)
            fits[case]={'source_chunk':chunk,'fit_path':fit,'raw_fit_sha256':dict((n,h) for h,n in pairs)[fit+'/private-fit.rds'],'scientific_status':'REVIEW'}
        selected=[n for n in names if n.startswith('W1/') and not n.endswith('.rds')]+['source.json','status.json','installed-files.json','built-package.sha256']
        schemas=[n for n in selected if n.endswith('/schema.tsv')]
        for n in schemas:
            prefix=n.removesuffix('schema.tsv');s=table(z.read(n));v=table(z.read(prefix+'values.tsv'));q=table(z.read(prefix+'status.tsv'))
            expected=[row[0] for row in s[1:]]
            if not v or not q or v[0]!=expected or q[0]!=expected or len(v)!=len(q) or any(len(row)!=len(expected) for row in v+q):raise ValueError('portable table shape mismatch '+prefix)
            if any(x not in ('OK','NA','NaN','+Inf','-Inf') for row in q[1:] for x in row):raise ValueError('unknown value status '+prefix)
        receipt={'original_archive_sha256':digest(a.archive.read_bytes()),'source':U,'engine':LOCK,'capture_source':source['capture_source'],'fits':fits,'portable_tables':len(schemas),'scientific_acceptance':False,'mediation_presentation_status':'REVIEW_MISSING_INTERVAL_COLUMNS','redistribution':'PRIVATE_ONLY; dataset rights unresolved','scope':'byte-preserving portable reference export; raw RDS retained in original'}
        a.out.mkdir();dst=a.out/'R15-W1-private-portable.zip';manifest=[]
        with zipfile.ZipFile(dst,'w',zipfile.ZIP_DEFLATED) as out:
            for n in sorted(set(selected)):
                b=z.read(n);out.writestr(n,b);manifest.append(digest(b)+'  '+n+'\n')
            b=(json.dumps(receipt,indent=2)+'\n').encode();out.writestr('EXPORT_RECEIPT.json',b);manifest.append(digest(b)+'  EXPORT_RECEIPT.json\n');out.writestr('SHA256SUMS',''.join(manifest))
        print(dst,digest(dst.read_bytes()));return 0
if __name__=='__main__':raise SystemExit(main())
