#!/usr/bin/env python3
"""R12 candidate validation. Explicit central authorization; no network fetch/install of dependencies."""
import argparse, hashlib, json, os, pathlib, shutil, subprocess, tarfile, zipfile
PIN="a14c2ee587f3e22364fbd837f10d653ef9b6dc55"
def sha(p):
    h=hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda:f.read(1024*1024),b""): h.update(b)
    return h.hexdigest()
def main():
    a=argparse.ArgumentParser()
    a.add_argument("clone",type=pathlib.Path);a.add_argument("out",type=pathlib.Path)
    a.add_argument("--authorize",action="store_true")
    a.add_argument("--mode",choices=("targeted","full","both"),default="targeted")
    q=a.parse_args()
    if not q.authorize: a.error("central authorization required")
    for k in ("git","R","Rscript"):
        if not shutil.which(k): a.error("missing "+k)
    clone=q.clone.resolve();out=q.out.resolve()
    if out.exists(): a.error("output must not exist")
    if subprocess.check_output(["git","-C",str(clone),"rev-parse",PIN+"^{commit}"],text=True).strip()!=PIN:
        a.error("pin mismatch")
    out.mkdir();e=out/"evidence";e.mkdir();src=out/"source";src.mkdir();lib=out/"library";lib.mkdir()
    env=os.environ.copy()
    for k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): env[k]="1"
    env["R_LIBS"]=str(lib)+os.pathsep+env.get("R_LIBS","")
    env.update(R12_LIB=str(lib),R12_SOURCE=str(src),R12_EVIDENCE=str(e),NOT_CRAN="true")
    codes={}
    def run(label,args,cwd=out):
        with (e/(label+".log")).open("wb") as f:
            f.write((repr(args)+"\n").encode());f.flush()
            p=subprocess.run(args,cwd=cwd,env=env,stdout=f,stderr=subprocess.STDOUT,check=False)
        codes[label]=p.returncode
        return p.returncode
    try:
        archive=out/"pinned-source.tar"
        with archive.open("wb") as f:
            subprocess.run(["git","-C",str(clone),"archive","--format=tar",PIN],stdout=f,check=True)
        (e/"source.json").write_text(json.dumps({"commit":PIN,"archive_sha256":sha(archive),"mode":q.mode},indent=2))
        with tarfile.open(archive) as tf:
            for m in tf.getmembers():
                if not (m.isfile() or m.isdir()) or not (src/m.name).resolve().is_relative_to(src):
                    raise ValueError("unsafe source member")
            tf.extractall(src)
        scripts=src/"research_ledger"/"tracks"/"R"/"R12-validation"
        run("R-version",["R","--version"])
        if run("reporting",["Rscript","--vanilla",str(scripts/"test-reporting.R"),str(scripts)])!=0:
            raise RuntimeError("reporting regression failed before package build")
        args=["R","CMD","build"]
        if q.mode=="targeted": args+=["--no-build-vignettes"]
        if run("build",args+[str(src)])==0:
            tarballs=list(out.glob("INLAvaan_*.tar.gz"))
            if len(tarballs)!=1: raise ValueError("expected exactly one build tarball")
            tar=tarballs[0];(e/"built-package.sha256").write_text(sha(tar)+"  "+tar.name+"\n")
            if q.mode in ("targeted","both"):
                if run("install",["R","CMD","INSTALL","--library="+str(lib),str(tar)])==0:
                    script=e/"targeted.R"
                    script.write_text(""" .libPaths(c(Sys.getenv("R12_LIB"),.libPaths()))
options(inlavaan.native_path=FALSE,inlavaan.native_curvature=FALSE,inlavaan.native_taylor=FALSE)
library(INLAvaan)
print(sessionInfo())
stopifnot(normalizePath(find.package("INLAvaan"))==normalizePath(file.path(Sys.getenv("R12_LIB"),"INLAvaan")))
source(file.path(Sys.getenv("R12_SOURCE"),"research_ledger","tracks","R","R12-validation","reporting.R"))
r <- testthat::test_dir(file.path(Sys.getenv("R12_SOURCE"),"tests","testthat"),filter="^(r11-target|r12-abi|interface)$",load_package="installed",package="INLAvaan",stop_on_failure=FALSE,stop_on_warning=FALSE)
d <- write_test_report(r,Sys.getenv("R12_EVIDENCE"))
print(d)
expected<-c("test-r11-target.R","test-r12-abi.R","test-interface.R")
if(!setequal(basename(d$file),expected) || any(d$failed>0 | d$error | d$skipped | d$warning>0) || any(d$passed<=0)) quit(status=2L)
""")
                    run("targeted",["Rscript","--vanilla",str(script)])
            if q.mode in ("full","both"):
                # Standard check may install again; the exact same tarball is reused.
                # No snapshot auto-acceptance, missing-Suggests bypass, or warning filtering.
                run("full-check",["R","CMD","check","--as-cran","--no-manual",str(tar)])
                for d in out.glob("INLAvaan.Rcheck"):
                    for file in d.rglob("*"):
                        if file.is_file() and (file.name in ("00check.log","00install.out") or file.suffix in (".Rout",".fail")):
                            dest=e/"check"/file.relative_to(d);dest.parent.mkdir(parents=True,exist_ok=True)
                            shutil.copyfile(file,dest)
    except Exception as ex:
        (e/"runner-error.txt").write_text(repr(ex));codes["runner"]=1
    finally:
        # Exit status alone is not a clean CRAN result; inspect full check logs.
        required=["reporting","build"]+(["install","targeted"] if q.mode in ("targeted","both") else [])+(["full-check"] if q.mode in ("full","both") else [])
        ok=all(codes.get(k)==0 for k in required) and not codes.get("runner",0)
        (e/"status.json").write_text(json.dumps({"pin":PIN,"mode":q.mode,"codes":codes,
             "required_processes_exit_zero":ok,"full_check_requires_log_review":q.mode!="targeted"},indent=2))
        (e/"SHA256SUMS").write_text("".join(sha(f)+"  "+f.relative_to(e).as_posix()+"\n" for f in sorted(e.rglob("*")) if f.is_file()))
        with zipfile.ZipFile(out/"R12-return.zip","w",zipfile.ZIP_DEFLATED) as z:
            for f in sorted(e.rglob("*")):
                if f.is_file(): z.write(f,f.relative_to(e).as_posix())
        print("Return:",out/"R12-return.zip",sha(out/"R12-return.zip"))
    return 0 if ok else 2
if __name__=="__main__": raise SystemExit(main())
