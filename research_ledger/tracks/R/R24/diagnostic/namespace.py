#!/usr/bin/env python3
"""One R24 namespace-only diagnostic, no numerical runner invocation."""
import base64,csv,hashlib,importlib.util,json,os,pathlib,re,signal,subprocess,sys,tempfile,time,zipfile
P=pathlib.Path
HERE=P(__file__).resolve().parent
HELPER='0e44103cfcc2118b869433c2ee4f9d0c45d44055f27a465f92b96d7ab938c5f8'
assert sys.version_info >= (3,12) and __debug__ and not os.getenv('PYTHONOPTIMIZE')
assert hashlib.sha256((HERE/'R23-R-dispatch.py').read_bytes()).hexdigest()==HELPER
spec=importlib.util.spec_from_file_location('transport',HERE/'R23-R-dispatch.py');h=importlib.util.module_from_spec(spec);spec.loader.exec_module(h)
FAIL='dbe72f7ba0ba3727798dcd4816fa98f46fe0439e089b1d04a8ba1d8d199ee8bd'
FAIL_PIN='167a5132d34d9493e99a95f8f5567f503f461fe2'
PROPOSAL=h.MODES['mediation'][0]
U='8fcb845eadd12f62583d49e241dcd39152c3bdf2'
DISPATCH='903b1addf64bee08e7ce605ed3ead155c41ff149'
D=P.home()/'Downloads';ROOT=D/'INLAvaan-R24-R-namespace-diagnostic';OLD=D/'INLAvaan-R23-R-mediation';LIB=D/'INLAvaan-R14-W1-retry-p7jAjn/results/library'
KEYS=['R_LIBS','R_LIBS_USER','R_LIBS_SITE','R_ENVIRON_USER','R_PROFILE_USER','OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS','BLIS_NUM_THREADS']
PKGS=['INLAvaan','cli','lavaan','mnormt','pbivnorm','quadprog']
def require(x,msg):
    if not x:raise ValueError(msg)
def write(p,x):p.write_text(json.dumps(x,indent=2,sort_keys=True)+'\n')
def tree(p):
    require(p.is_dir(),'missing tree '+str(p));return {x.relative_to(p).as_posix():h.sha(x.read_bytes()) for x in sorted(p.rglob('*')) if x.is_file()}
def read_tsv(p):
    with p.open(newline='') as f:return list(csv.DictReader(f,delimiter='\t'))
def seal(e,z):
    files=sorted(x for x in e.rglob('*') if x.is_file());require(not (e/'SHA256SUMS').exists(),'existing manifest')
    (e/'SHA256SUMS').write_text(''.join(h.sha(x.read_bytes())+'  '+x.relative_to(e).as_posix()+'\n' for x in files))
    with zipfile.ZipFile(z,'x',zipfile.ZIP_DEFLATED) as a:
        for x in [*files,e/'SHA256SUMS']:a.write(x,x.relative_to(e).as_posix())
    h.verify(z)
def env_for(which,parent,lib):
    env=parent.copy();env.update({k:'1' for k in KEYS[5:9]});env.update(R_LIBS=str(lib)+os.pathsep+parent.get('R_LIBS',''),R_ENVIRON_USER='/dev/null',R_PROFILE_USER='/dev/null')
    if which=='failed':env.update(R_LIBS_USER=str(lib),BLIS_NUM_THREADS='1',R21_EXPECTED_LIB=str(lib))
    return env
def selected(rows):
    require([r['package'] for r in rows]==PKGS,'wrong selected package order');return {r['path']:tree(P(r['path'])) for r in rows if r['path']}
def arm(name,e,parent,known):
    dest=e/name;dest.mkdir();env=env_for(name,parent,LIB);write(dest/'launcher-environment.json',{k:env.get(k) for k in KEYS})
    script=HERE/'namespace.R';cmd=['Rscript','--vanilla',str(script),str(LIB),str(dest)]
    with (dest/'R.log').open('wb') as log:
        proc=subprocess.Popen(cmd,cwd=dest,env=env,stdout=log,stderr=subprocess.STDOUT,start_new_session=True)
        try:
            start=time.monotonic();pre=dest/'selected-before.tsv'
            while not pre.is_file() and proc.poll() is None and time.monotonic()-start<60:time.sleep(.05)
            require(pre.is_file(),'R stopped or timed out before path inventory')
            rows=read_tsv(pre);before=selected(rows);write(dest/'selected-tree-before.json',before)
            require(before.get(str((LIB/'INLAvaan').resolve())) is not None,'retained INLAvaan not selected')
            (dest/'NAMESPACE-ONLY').write_text('read-only namespace load only\n');code=proc.wait(timeout=max(1,180-(time.monotonic()-start)))
        finally:
            if proc.poll() is None:os.killpg(proc.pid,signal.SIGKILL);proc.wait()
    after={p:tree(P(p)) for p in before};write(dest/'selected-tree-after.json',after);require(before==after,'selected dependency bytes changed')
    loaded=read_tsv(dest/'loaded-after.tsv');require(all(not r['path'] or r['path'] in before for r in loaded),'loaded path not in pre-inventory')
    versions={r['package']:r['version'] for r in loaded};paths={r['package']:r['path'] for r in loaded};rv=read_tsv(dest/'R-version.tsv')[0]['version']
    match={p:(before[p]==known[p] if p in known else None) for p in before};write(dest/'historical-dependency-match.json',match)
    result={'exit':code,'R_version':rv,'loaded_versions':versions,'loaded_paths':paths,'historical_identity_match':match,'same_retained':paths['INLAvaan']==str((LIB/'INLAvaan').resolve())}
    write(dest/'result.json',result);return result

def publish(z):
    h.verify(z);require(z.name=='R24-R-namespace-diagnostic.zip','wrong archive name')
    with zipfile.ZipFile(z) as a:require(json.loads(a.read('status.json'))['diagnostic_only'] is True,'wrong diagnostic status')
    with tempfile.TemporaryDirectory(prefix='R24-R-publish-') as t:
        tmp=P(t);repo,publisher=h.checkout(tmp)
        raw=json.loads(subprocess.check_output(['gh','api','repos/'+h.REPO+'/contents/tools/publish.py?ref='+h.PIN],env=h.ENV))
        b=base64.b64decode(raw['content']);require(raw['sha']==h.PUBLISH_BLOB and h.blob(b)==h.PUBLISH_BLOB and b==publisher.read_bytes(),'publisher identity mismatch')
        digest,size,g=h.verify(z)
        cmd=[sys.executable,'-B',str(publisher),'--producer','R','--round','R24','--kind','namespace-only-diagnostic;central='+DISPATCH+';prior-refusal='+FAIL,'--source-commit',U,'--expected-sha256',digest,str(z)]
        result=subprocess.run(cmd,env=h.ENV,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True);print(result.stdout,flush=True);require(result.returncode==0,'publication failed; retry transfer only')
        commits=re.findall(r'^PUBLISHED_COMMIT=([0-9a-f]{40})$',result.stdout,re.M);require(len(commits)==1,'publisher receipt missing');c=commits[0];h.fetch(repo,c);rec=h.record(repo,c,digest);require(rec is not None and rec['size']==size and rec['git_blob_sha']==g and rec['round']=='R24','publication registry mismatch');b=h.git(repo,'show',c+':'+rec['path']);require(h.sha(b)==digest and h.blob(b)==g and len(b)==size,'published bytes mismatch');print('PUBLICATION_VERIFIED',c,h.record_path(digest),flush=True)

def diagnose():
    os.umask(0o077);ROOT.mkdir(mode=0o700);e=ROOT/'evidence';e.mkdir();status={'diagnostic_only':True,'no_sampling':True,'no_inference_refit':True,'no_install':True,'central_review_required':True,'scientific_acceptance':False,'complete':False};prior=None;expected=None;known_before=None
    try:
        prior=tree(OLD);write(e/'failed-root-before.json',prior)
        failed=OLD/'results/R21-mediation-private-return.zip';h.verify(failed,FAIL,3452,4)
        claim=json.loads((OLD/'RUNNER-CLAIM').read_text());require(claim['runner_sha256']==PROPOSAL and claim['source_commit']==U,'original claim mismatch')
        w1=OLD/'archives/R14-W1-private-return(1).zip';ro=OLD/'archives/R19-postfit-private-return.zip';proposal=OLD/'archives/R21-R-mediation-proposal.zip';h.verify(w1,h.W1,2840937,5784);h.verify(ro,h.READ,55935,17);h.verify(proposal,PROPOSAL,12577,6)
        with zipfile.ZipFile(proposal) as a:
            for n in ['run-reference.py','shared.py','mediation.R']:require(a.read(n)==(OLD/'runner'/n).read_bytes(),'original runner changed '+n)
        with zipfile.ZipFile(w1) as a:expected=json.loads(a.read('installed-files.json'))
        with zipfile.ZipFile(ro) as a:require(len(expected)==42 and all(json.loads(a.read(n+'/input.json'))['installed']==expected for n in ['HS','FIML']),'original receipt mismatch')
        require(tree(LIB/'INLAvaan')==expected,'42 retained package identities mismatch');write(e/'installed-before.json',expected)
        with tempfile.TemporaryDirectory(prefix='R24-R-input-') as t:
            t=P(t);repo,_=h.checkout(t);stage=h.recover(repo,h.PIN,h.STAGE,t/'stage',2138835,19);h.fetch(repo,FAIL_PIN);rf=h.recover(repo,FAIL_PIN,FAIL,t/'failure',3452,4);require(rf.read_bytes()==failed.read_bytes(),'registered refusal mismatch')
            with zipfile.ZipFile(stage) as a:
                b=a.read('dependencies-before.json');require(b==a.read('dependencies-after.json') and h.sha(b)=='ff70f6acee657f860727a1c529b8ce49521c2c56ecb6a12c929a405e119323a0','Stage A dependency receipt mismatch');known={str(P(p).resolve()):v for p,v in json.loads(b).items() if P(p).name in PKGS[1:]}
        require(len(known)==5,'expected five historical dependency trees');known_before={p:tree(P(p)) if P(p).is_dir() else None for p in known};write(e/'historical-dependency-before.json',known_before);write(e/'historical-dependency-reference.json',known)
        write(e/'input.json',{'diagnostic_cwd':'fresh arm directory; not historical execution cwd','W1':h.W1,'read_only':h.READ,'failed_return':FAIL,'proposal':PROPOSAL,'stage_A_dependency_reference':h.STAGE,'source':U,'central':DISPATCH,'historical_parent_environment_not_archived':True,'comparison':'current parent shell, exact original launcher transformations','diagnostic_script_sha256':h.sha((HERE/'namespace.R').read_bytes()),'wrapper_sha256':h.sha(P(__file__).read_bytes())})
        parent=os.environ.copy();write(e/'parent-relevant-environment.json',{k:parent.get(k) for k in KEYS});(ROOT/'DIAGNOSTIC-CLAIM').write_text('one bounded namespace diagnostic: failed vs successful launcher\n')
        results={}
        for name in ['failed','successful']:
            try:results[name]=arm(name,e,parent,known)
            except Exception as ex:results[name]={'error':repr(ex)}
        write(e/'comparison.json',results);status['complete']=all('exit' in v for v in results.values());status['recovered_namespace_only']=status['complete'] and results['successful']['exit']==0 and results['successful']['same_retained'] and results['successful']['R_version']=='4.6.2' and results['successful']['loaded_versions']['cli']=='3.6.6' and results['successful']['loaded_versions']['lavaan']=='0.7.3'
    except BaseException as ex:status['error']=repr(ex)
    finally:
        try:
            if prior is not None:
                q=tree(OLD);write(e/'failed-root-after.json',q);require(q==prior,'original failed root changed')
            if expected is not None:
                q=tree(LIB/'INLAvaan');write(e/'installed-after.json',q);require(q==expected,'retained installation changed')
            if known_before is not None:
                q={p:tree(P(p)) if P(p).is_dir() else None for p in known_before};write(e/'historical-dependency-after.json',q);require(q==known_before,'existing dependency changed')
        except BaseException as ex:status['immutability_error']=repr(ex);status['complete']=False;status['recovered_namespace_only']=False
        write(e/'status.json',status);z=ROOT/'R24-R-namespace-diagnostic.zip';seal(e,z);print('LOCAL_RETURN',z,flush=True)
    try:publish(z)
    except Exception as ex:print('PUBLICATION FAILED; preserved',z,repr(ex));return 3
    return 0 if status['complete'] else 2
if __name__=='__main__':
    if sys.argv[1:]==['diagnose']:raise SystemExit(diagnose())
    if len(sys.argv)==3 and sys.argv[1]=='publish-only':publish(P(sys.argv[2]).resolve(strict=True));raise SystemExit(0)
    raise SystemExit('diagnose OR publish-only ARCHIVE; never invokes numerical runner')
