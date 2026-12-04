#!/usr/bin/env python3
"""Targeted R11 candidate validation; central authorization required."""
import argparse, hashlib, io, json, os, pathlib, shutil, subprocess, tarfile, zipfile
PIN="71b6bd8974586a92bd75da6748f32ad0e173b353"
def sha(p):
    h=hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda:f.read(1024*1024),b""): h.update(b)
    return h.hexdigest()
def main():
    a=argparse.ArgumentParser();a.add_argument("clone",type=pathlib.Path);a.add_argument("out",type=pathlib.Path);a.add_argument("--authorize",action="store_true")
    q=a.parse_args()
    if not q.authorize: a.error("central authorization required")
    for k in ("git","R","Rscript"):
        if not shutil.which(k): a.error("missing "+k)
    clone=q.clone.resolve();out=q.out.resolve()
    if out.exists(): a.error("output must not exist")
    if subprocess.check_output(["git","-C",str(clone),"rev-parse",PIN+"^{commit}"],text=True).strip()!=PIN: a.error("pin mismatch")
    out.mkdir();e=out/"evidence";e.mkdir();src=out/"source";src.mkdir();lib=out/"library";lib.mkdir()
    env=os.environ.copy()
    for k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): env[k]="1"
    env["R_LIBS"]=str(lib)+os.pathsep+env.get("R_LIBS","")
    env["R11_LIB"]=str(lib);env["R11_SOURCE"]=str(src);env["R11_EVIDENCE"]=str(e)
    env["NOT_CRAN"]="true"
    codes={}
    def run(label,args,cwd=out):
        with (e/(label+".log")).open("wb") as f:
            f.write((repr(args)+"\n").encode());f.flush()
            p=subprocess.run(args,cwd=cwd,env=env,stdout=f,stderr=subprocess.STDOUT,check=False)
        codes[label]=p.returncode
        return p.returncode
    try:
        archive=out/"pinned-source.tar"
        with archive.open("wb") as f: subprocess.run(["git","-C",str(clone),"archive","--format=tar",PIN],stdout=f,check=True)
        (e/"source.json").write_text(json.dumps({"commit":PIN,"archive_sha256":sha(archive)},indent=2))
        with tarfile.open(archive) as tf:
            for m in tf.getmembers():
                if not (m.isfile() or m.isdir()) or not (src/m.name).resolve().is_relative_to(src): raise ValueError("unsafe source member")
            tf.extractall(src)
        run("R-version",["R","--version"])
        if run("build",["R","CMD","build","--no-build-vignettes",str(src)])==0:
            tarballs=list(out.glob("INLAvaan_*.tar.gz"))
            if len(tarballs)!=1: raise ValueError("expected exactly one build tarball")
            (e/"built-package.sha256").write_text(sha(tarballs[0])+"  "+tarballs[0].name+"\n")
            if run("install",["R","CMD","INSTALL","--library="+str(lib),str(tarballs[0])])==0:
                script=e/"targeted.R"
                script.write_text(""" .libPaths(c(Sys.getenv("R11_LIB"),.libPaths()))
options(inlavaan.native_path=FALSE,inlavaan.native_curvature=FALSE,inlavaan.native_taylor=FALSE)
library(INLAvaan)
print(sessionInfo())
print(find.package("INLAvaan"))
stopifnot(normalizePath(find.package("INLAvaan"))==normalizePath(file.path(Sys.getenv("R11_LIB"),"INLAvaan")))
r <- testthat::test_dir(file.path(Sys.getenv("R11_SOURCE"),"tests","testthat"),filter="^(r10-progress|r10-route|r10-serialization|r11-target|interface|method-loglik)$",load_package="installed",package="INLAvaan",stop_on_failure=FALSE,stop_on_warning=FALSE)
saveRDS(r,file.path(Sys.getenv("R11_EVIDENCE"),"testthat.rds"))
d <- as.data.frame(r)
write.csv(d,file.path(Sys.getenv("R11_EVIDENCE"),"results.csv"),row.names=FALSE)
print(d)
if(!nrow(d) || any(d$failed>0 | d$error | d$skipped | d$warning>0)) quit(status=2L)
""")
                run("targeted",["Rscript","--vanilla",str(script)])
    except Exception as ex:
        (e/"runner-error.txt").write_text(repr(ex));codes["runner"]=1
    finally:
        (e/"status.json").write_text(json.dumps({"pin":PIN,"codes":codes,"targeted_completed_without_reported_failure":codes.get("targeted")==0},indent=2))
        (e/"SHA256SUMS").write_text("".join(sha(p)+"  "+p.name+"\n" for p in sorted(e.iterdir()) if p.is_file()))
        with zipfile.ZipFile(out/"R11-targeted-return.zip","w",zipfile.ZIP_DEFLATED) as z:
            for p in sorted(e.iterdir()): z.write(p,p.name)
        print("Return:",out/"R11-targeted-return.zip",sha(out/"R11-targeted-return.zip"))
    return 0 if codes.get("targeted")==0 else 2
if __name__=="__main__": raise SystemExit(main())
