#!/usr/bin/env python3
"""R23 transport only. Exact sealed R numerical runners are not modified."""
import argparse, hashlib, json, os, pathlib, re, shutil, stat, subprocess, sys, tempfile, zipfile
P = pathlib.Path
REPO = 'AlexandreBSimas/INLAvaanAttachments-'
PIN = '5d39347412b05aaef6307c0851f12e85bc83c930'
PUBLISH_BLOB = '81904c4a6276d4d31189c572a17c5b41b9cc18e4'
DISPATCH = 'baa07179fb7825aa17351e33ac99d9c004ea3d2a'
W1 = '01d56d845c4c0c5e2c0f267870cf2c77ee6758e5bb2aecde8a7f3e1537969aa2'
STAGE = '564d18ff813451dc89885e0a970ca6fb2c31269aac7c62f4a2c4a1aa42a49902'
READ = 'b8a31c8c7472474bcba93262218453d1b8722c6564ace0b7b5e0070ddca8c779'
REFS = [('R17-missing-return.zip','f0132b2b0a3c6d8894478edfc5c00d634af207bf7cc52796bf42b3492645902c',1119162,1629),('R20-original-observed-private-fixture.zip','47644c11cb9b06a5e429583d173ecbe86c075d0f4a8e53c6cb70d4707f9a3fc5',5495,3)]
MODES = {'stage-b':('bcc66390222340ff0d4f8a776fac37b5e14e72becee126ce73a1624c818e2b5a',14011,8,STAGE,2138835,19,'INLAvaan-R20-stage-A-jHFbIu/results','acf4e16167af22930f5c1dc557e9c2cfbe89e4eb','9142d88d1e329c09f147187fb42cf8cadb154cc8'), 'mediation':('cfbf21ef751470cbad39927b88a23ae1629f57d16d40f054028c91f93de57667',12577,6,READ,55935,17,'INLAvaan-R14-W1-retry-p7jAjn/results','8fcb845eadd12f62583d49e241dcd39152c3bdf2','fff59840ee530f7fbe805af2bde443df8202e585')}
ENV = {**os.environ,'GIT_TERMINAL_PROMPT':'0'}
GIT = ['git','-c','credential.helper=','-c','credential.helper=!gh auth git-credential']
def sha(b): return hashlib.sha256(b).hexdigest()
def blob(b): return hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()
def require(ok,msg):
    if not ok: raise ValueError(msg)
def verify(p,h=None,size=None,count=None):
    b=p.read_bytes(); digest=sha(b)
    require(h is None or h==digest,'SHA256 mismatch: '+p.name)
    require(size is None or size==len(b),'size mismatch: '+p.name)
    with zipfile.ZipFile(p) as z:
        names=z.namelist(); require(len(names)==len(set(names)),'duplicate ZIP members')
        for m in z.infolist():
            n=m.filename; q=pathlib.PurePosixPath(n)
            require(not m.is_dir() and not q.is_absolute() and '..' not in q.parts and '\\' not in n and str(q)==n and stat.S_IFMT(m.external_attr>>16) in (0,stat.S_IFREG),'unsafe member '+n)
        rows=[s.split('  ',1) for s in z.read('SHA256SUMS').decode().splitlines()]; d={n:v for v,n in rows}
        require(len(rows)==len(d) and set(d)==set(names)-{'SHA256SUMS'} and (count is None or count==len(d)),'manifest coverage')
        require(z.testzip() is None and all(sha(z.read(n))==v for n,v in d.items()),'CRC or manifest hash mismatch')
    print('VERIFIED',p,digest,len(b),f'{len(d)}/{len(d)}',flush=True)
    return digest,len(b),blob(b)
def git(cwd,*args): return subprocess.check_output(GIT+list(args),cwd=cwd,env=ENV)
def private():
    x=json.loads(subprocess.check_output(['gh','api','repos/'+REPO],env=ENV))
    require(x['full_name']==REPO and x['private'] is True and x['permissions']['push'],'exact private writable repository required')
def checkout(tmp):
    private(); repo=tmp/'repo'; repo.mkdir(); git(repo,'init','-q'); git(repo,'remote','add','origin','https://github.com/'+REPO+'.git'); fetch(repo,PIN)
    publisher=tmp/'publish.py'; b=git(repo,'show',PIN+':tools/publish.py'); require(blob(b)==PUBLISH_BLOB,'publisher blob mismatch'); publisher.write_bytes(b)
    return repo,publisher
def fetch(repo,ref):
    git(repo,'fetch','--depth=1','--no-tags','origin',ref); c=git(repo,'rev-parse','FETCH_HEAD').decode().strip()
    if re.fullmatch('[0-9a-f]{40}',ref): require(c==ref,'fetched commit mismatch')
    return c
def record_path(h): return 'registry/sha256/'+h+'.json'
def record(repo,c,h):
    p=record_path(h); status=subprocess.run(GIT+['cat-file','-e',c+':'+p],cwd=repo,env=ENV,stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL).returncode
    if status: return None
    r=json.loads(git(repo,'show',c+':'+p)); n=r['filename']; require(r['schema']==1 and r['sha256']==h and n==P(n).name and n not in ('.','..') and '\\' not in n and r['path']=='objects/'+h+'/'+n,'invalid registry record'); return r
def recover(repo,c,h,dest,size=None,count=None):
    r=record(repo,c,h); require(r is not None,'missing registry '+h); b=git(repo,'show',c+':'+r['path']); require(blob(b)==r['git_blob_sha'] and len(b)==r['size'] and sha(b)==h,'registry payload mismatch'); dest.mkdir(parents=True,exist_ok=True); p=dest/r['filename']; require(not p.exists(),'refuse overwrite'); p.write_bytes(b); verify(p,h,size,count); return p
def publish(repo,publisher,paths,kind,source=None):
    identities=[verify(p) for p in paths]; cmd=[sys.executable,'-B',str(publisher),'--producer','R','--round','R23','--kind',kind]
    if source: cmd+=['--source-commit',source]
    if len(paths)==1: cmd+=['--expected-sha256',identities[0][0]]
    result=subprocess.run(cmd+[str(p) for p in paths],env=ENV,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True); print(result.stdout,flush=True)
    require(result.returncode==0,'publication failed; retry transfer only')
    c=re.findall(r'^PUBLISHED_COMMIT=([0-9a-f]{40})$',result.stdout,re.M); require(len(c)==1,'publisher commit receipt absent'); c=c[0]; fetch(repo,c)
    for h,n,g in identities:
        r=record(repo,c,h); require(r is not None and r['size']==n and r['git_blob_sha']==g,'publication receipt mismatch'); b=git(repo,'show',c+':'+r['path']); require(sha(b)==h and len(b)==n and blob(b)==g,'published bytes mismatch'); print('PUBLICATION_VERIFIED',c,record_path(h),flush=True)
def references(downloads):
    with tempfile.TemporaryDirectory(prefix='R23-R-transfer-') as d:
        tmp=P(d); repo,publisher=checkout(tmp); current=fetch(repo,'refs/heads/main'); paths=[]
        for name,h,size,count in REFS:
            if record(repo,current,h) is not None:
                recover(repo,current,h,tmp/'registered',size,count); print('ALREADY_REGISTERED',current,record_path(h)); continue
            candidates=sorted(downloads.rglob(name[:-4]+'*.zip')); p=next((x for x in candidates if x.is_file() and x.stat().st_size==size and sha(x.read_bytes())==h),None)
            require(p is not None,'exact historical file not found in Downloads: '+name); verify(p,h,size,count); q=tmp/name; shutil.copyfile(p,q); paths.append(q)
        if paths: publish(repo,publisher,paths,'historical-reference-transfer:R17-missing-capture-and-R20-original-observed-derivative; accepted-R22=9d15d2280ca5f4b2ae6ea0d37b04a55987f5c9c2')
def kind_for(mode,refusal=False):
    h,_,_,_,_,_,_,source,core=MODES[mode]; return ('dispatch-refusal' if refusal else 'actual-return')+':'+mode+';runner-sha256='+h+';central-dispatch='+DISPATCH+';engine='+core

def publish_return(mode,p):
    h=verify(p)[0]; expected='R21-'+mode+'-private-return.zip'; refusal='R23-'+mode+'-dispatch-refusal.zip'
    require(p.name in (expected,refusal),'not an authorized R23 return filename')
    with zipfile.ZipFile(p) as z:
        if p.name==expected: require(json.loads(z.read('status.json'))['mode']==mode,'wrong runner mode')
        else: require(json.loads(z.read('dispatch-status.json'))['mode']==mode,'wrong wrapper mode')
    with tempfile.TemporaryDirectory(prefix='R23-R-publish-') as d:
        repo,publisher=checkout(P(d)); publish(repo,publisher,[p],kind_for(mode,p.name==refusal),MODES[mode][7])

def seal_refusal(root,mode,error):
    z=root/('R23-'+mode+'-dispatch-refusal.zip'); receipt={'mode':mode,'error':str(error),'scientific_acceptance':False,'runner_invocation_claimed':(root/'RUNNER-CLAIM').exists(),'no_automatic_retry':True,'sealed_runner_sha256':MODES[mode][0]}; payload={'dispatch-status.json':(json.dumps(receipt,indent=2)+'\n').encode()}
    for name in ('machinery.log','runner.log','RUNNER-CLAIM'):
        p=root/name
        if p.is_file(): payload[name]=p.read_bytes()
    evidence=root/'results'/'evidence'
    if evidence.is_dir():
        for p in sorted(evidence.rglob('*')):
            if p.is_file() and not p.is_symlink(): payload['partial-evidence/'+p.relative_to(evidence).as_posix()]=p.read_bytes()
    payload['SHA256SUMS']=''.join(sha(b)+'  '+n+'\n' for n,b in payload.items()).encode()
    with zipfile.ZipFile(z,'x',zipfile.ZIP_DEFLATED) as f:
        for n,b in payload.items(): f.writestr(n,b)
    verify(z); return z

def execute(mode,downloads):
    h,size,count,receipt,rs,rc,retained,source,core=MODES[mode]; root=downloads/('INLAvaan-R23-R-'+mode); root.mkdir(mode=0o700); print('ONE-SHOT ROOT',root,flush=True)
    result=None; code=2
    try:
        with tempfile.TemporaryDirectory(prefix='R23-R-fetch-') as d:
            repo,_=checkout(P(d)); runner=recover(repo,PIN,h,root/'archives',size,count); w1=recover(repo,PIN,W1,root/'archives',2840937,5784); ref=recover(repo,PIN,receipt,root/'archives',rs,rc)
        dest=root/'runner'; dest.mkdir()
        with zipfile.ZipFile(runner) as z: z.extractall(dest)
        require((downloads/retained/'library/INLAvaan').is_dir(),'retained installation missing')
        with (root/'machinery.log').open('wb') as f: subprocess.run([sys.executable,'-B',str(dest/'test-machinery.py'),mode,str(w1)],cwd=dest,stdout=f,stderr=subprocess.STDOUT,check=True)
        cmd=[sys.executable,'-B',str(dest/'run-reference.py'),mode,str(w1),str(ref),str(downloads/retained),str(root/'results'),'--authorize']; (root/'RUNNER-CLAIM').write_text(json.dumps({'command':cmd,'runner_sha256':h,'source_commit':source,'core':core,'central_dispatch':DISPATCH},indent=2)+'\n')
        with (root/'runner.log').open('wb') as f: code=subprocess.run(cmd,cwd=dest,stdout=f,stderr=subprocess.STDOUT).returncode
        result=root/'results'/('R21-'+mode+'-private-return.zip'); verify(result)
        with zipfile.ZipFile(result) as z: require(json.loads(z.read('status.json'))['mode']==mode,'wrong returned mode')
    except Exception as e:
        print('DISPATCH REFUSAL OR FAILURE',repr(e),flush=True); result=seal_refusal(root,mode,e); code=2
    print('LOCAL_RETURN',result,'RUNNER_EXIT',code,flush=True)
    try: publish_return(mode,result)
    except Exception as e: print('TRANSFER FAILED:',repr(e),'PRESERVED:',result,flush=True); return 3
    return code

def main():
    os.umask(0o077); require(sys.version_info>=(3,12) and __debug__ and not os.getenv('PYTHONOPTIMIZE'),'Python >=3.12, assertions enabled required')
    a=argparse.ArgumentParser(description=__doc__); a.add_argument('operation',choices=['references','stage-b','mediation','publish-return','verify']); a.add_argument('args',nargs='*'); x=a.parse_args(); downloads=P.home()/'Downloads'
    if x.operation=='verify':
        require(len(x.args)>0,'verify requires archive paths'); [verify(P(f)) for f in x.args]; return 0
    if x.operation=='publish-return':
        require(len(x.args)==2 and x.args[0] in MODES,'publish-return MODE ARCHIVE'); publish_return(x.args[0],P(x.args[1]).resolve(strict=True)); return 0
    require(not x.args,'unexpected arguments'); require(downloads.is_dir(),'Downloads missing'); require(shutil.which('git') and shutil.which('gh'),'authenticated gh and git required')
    if x.operation=='references': references(downloads); return 0
    return execute(x.operation,downloads)
if __name__=='__main__': raise SystemExit(main())
