#!/usr/bin/env python3
"""W1 exact upstream reference capture. Private, no automatic host dispatch/MCMC/full check."""
import argparse,hashlib,json,os,pathlib,shutil,subprocess,tarfile,zipfile
UPSTREAM="8fcb845eadd12f62583d49e241dcd39152c3bdf2"
CAPTURE_SOURCE="8ebd30b7a25d75ecc7e7ac83f1082b7650e72b0f"
CAPTURE_PATH="research_ledger/tracks/R/website/R15-W1/capture.R"
LOCK="fff59840ee530f7fbe805af2bde443df8202e585"
def sha(p):
    h=hashlib.sha256()
    with p.open("rb") as f:
        for block in iter(lambda:f.read(1048576),b""): h.update(block)
    return h.hexdigest()
def git(repo,*args):
    return subprocess.check_output(["git","-C",str(repo),*args],text=True).strip()
def main():
    a=argparse.ArgumentParser()
    a.add_argument("rtrack",type=pathlib.Path)
    a.add_argument("upstream",type=pathlib.Path)
    a.add_argument("out",type=pathlib.Path)
    a.add_argument("--authorize",action="store_true")
    q=a.parse_args()
    if not q.authorize: a.error("central review and authorization of exact W1 pin required")
    if q.out.exists():a.error("fresh output required")
    for x in ["R","Rscript","git"]:
        if not shutil.which(x):a.error("missing "+x)
    rtrack=q.rtrack.resolve();up=q.upstream.resolve();out=q.out.resolve()
    for repo,pin in [(rtrack,CAPTURE_SOURCE),(up,UPSTREAM)]:
        if git(repo,"rev-parse",pin+"^{commit}")!=pin:a.error("exact commit unavailable")
    out.mkdir();e=out/"evidence";e.mkdir();src=out/"upstream-source";src.mkdir();lib=out/"library";lib.mkdir()
    env=os.environ.copy()
    for k in ["OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","VECLIB_MAXIMUM_THREADS"]:env[k]="1"
    env["R_LIBS"]=str(lib)+os.pathsep+env.get("R_LIBS","")
    codes={}
    def run(label,args):
        with (e/(label+".log")).open("wb") as f:
            f.write((repr([str(x) for x in args])+"\n").encode());f.flush()
            codes[label]=subprocess.run([str(x) for x in args],cwd=out,env=env,stdout=f,stderr=subprocess.STDOUT).returncode
        return codes[label]
    try:
        script=e/"capture.R"
        with script.open("wb") as f:
            subprocess.run(["git","-C",str(rtrack),"show",CAPTURE_SOURCE+":"+CAPTURE_PATH],stdout=f,check=True)
        tar=out/"upstream-source.tar"
        with tar.open("wb") as f:
            subprocess.run(["git","-C",str(up),"archive","--format=tar",UPSTREAM],stdout=f,check=True)
        with tarfile.open(tar) as tf:
            for m in tf.getmembers():
                if not (m.isfile() or m.isdir()) or not (src/m.name).resolve().is_relative_to(src):raise ValueError("unsafe archive member")
            tf.extractall(src)
        lock=src/"inst/inlavanilla.lock"
        if "Commit: "+LOCK not in lock.read_text():raise ValueError("engine lock mismatch")
        # Check all exact vendored bytes against upstream lock MD5.
        import re
        pairs=re.findall(r"File: (.+)\nMD5: ([0-9a-f]{32})",lock.read_text())
        if len(pairs)!=13:raise ValueError("unexpected vendor lock count")
        vendor={}
        for path,digest in pairs:
            data=(src/path).read_bytes().replace(b"\r\n",b"\n")
            if hashlib.md5(data).hexdigest()!=digest:raise ValueError("vendor mismatch "+path)
            vendor[path]=dict(md5=digest,sha256=hashlib.sha256(data).hexdigest())
        (e/"source.json").write_text(json.dumps(dict(upstream=UPSTREAM,tree=git(up,"rev-parse",UPSTREAM+"^{tree}"),
            engine_lock=LOCK,source_archive_sha256=sha(tar),capture_source=CAPTURE_SOURCE,
            capture_sha256=sha(script),vendor=vendor,scope="four W1 R references only; no MCMC; private; explicit missing tidyverse setup deviation if needed"),indent=2))
        if run("dependency-preflight",["Rscript","--vanilla","-e",
            'p<-c("lavaan","knitr","lme4","blavaan"); print(c(tidyverse_available=requireNamespace("tidyverse",quietly=TRUE))); print(sessionInfo()); print(vapply(p,function(x)if(requireNamespace(x,quietly=TRUE))as.character(packageVersion(x))else "MISSING","")); if(!all(vapply(p,requireNamespace,logical(1),quietly=TRUE)))quit(status=2L)'])!=0:raise RuntimeError("missing original dependencies; no installation authorized")
        if run("build",["R","CMD","build","--no-build-vignettes",src])!=0:raise RuntimeError("build failed")
        balls=list(out.glob("INLAvaan_*.tar.gz"))
        if len(balls)!=1:raise ValueError("expected one package tarball")
        pkg=balls[0];(e/"built-package.sha256").write_text(sha(pkg)+"  "+pkg.name+"\n")
        if run("install",["R","CMD","INSTALL","--library="+str(lib),pkg])!=0:raise RuntimeError("install failed")
        installed=lib/"INLAvaan"
        (e/"installed-files.json").write_text(json.dumps({f.relative_to(installed).as_posix():sha(f) for f in sorted(installed.rglob("*")) if f.is_file()},indent=2))
        run("capture",["Rscript","--vanilla",script,up,src,lib,e/"W1"])
    except Exception as ex:
        codes["runner"]=1;(e/"runner-error.txt").write_text(repr(ex))
    finally:
        ok=all(codes.get(k)==0 for k in ["dependency-preflight","build","install","capture"]) and not codes.get("runner",0)
        (e/"status.json").write_text(json.dumps(dict(upstream=UPSTREAM,capture_source=CAPTURE_SOURCE,codes=codes,
            processes_exit_zero=ok,scientific_acceptance=False,redistribution="PRIVATE_REVIEW",central_review_required=True),indent=2))
        (e/"SHA256SUMS").write_text("".join(sha(f)+"  "+f.relative_to(e).as_posix()+"\n" for f in sorted(e.rglob("*")) if f.is_file()))
        zp=out/"R15-W1-private-return.zip"
        with zipfile.ZipFile(zp,"w",zipfile.ZIP_DEFLATED) as z:
            for f in sorted(e.rglob("*")):
                if f.is_file():z.write(f,f.relative_to(e).as_posix())
        print("Private return:",zp,sha(zp))
    return 0 if ok else 2
if __name__=="__main__":raise SystemExit(main())
