#!/usr/bin/env python3
"""Separately pinned rolling-current R candidate. No historical reruns or full check."""
import argparse,hashlib,json,os,pathlib,shutil,subprocess,tarfile,zipfile
PIN="a327096307b3fd6f531c3865eb0fe6e065a5e8e3"
BASE="research_ledger/tracks/R"
def sha(p):
    h=hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda:f.read(1048576),b""):h.update(b)
    return h.hexdigest()
def main():
    a=argparse.ArgumentParser()
    a.add_argument("clone",type=pathlib.Path);a.add_argument("out",type=pathlib.Path)
    a.add_argument("--authorize",action="store_true")
    a.add_argument("--with-compat",action="store_true",help="separate central authorization for additional inherited diagnostic/prediction/deprecation files")
    q=a.parse_args()
    if not q.authorize:a.error("central approval of exact rolling validation required")
    if q.out.exists():a.error("fresh output required")
    for x in ["git","R","Rscript"]:
        if not shutil.which(x):a.error("missing "+x)
    clone=q.clone.resolve();out=q.out.resolve()
    if subprocess.check_output(["git","-C",str(clone),"rev-parse",PIN+"^{commit}"],text=True).strip()!=PIN:a.error("exact pin unavailable")
    out.mkdir();e=out/"evidence";e.mkdir();src=out/"source";src.mkdir();lib=out/"library";lib.mkdir()
    env=os.environ.copy()
    for k in ["OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","VECLIB_MAXIMUM_THREADS"]:env[k]="1"
    env.update(NOT_CRAN="true",R15_LIB=str(lib),R15_SOURCE=str(src),R15_EVIDENCE=str(e),R14_CFA_EVIDENCE=str(e),R16_EVIDENCE=str(e),R_LIBS=str(lib)+os.pathsep+env.get("R_LIBS",""))
    codes={};expected=["r14-native-cfa","r14-fallback","r15-derived","r13-cfa","interface","r13-provenance","r10-serialization","engine-adapter"]
    compat=["deprecate","deprecation","diagnostics","predict","multilevel"]
    def run(label,args):
        with (e/(label+".log")).open("wb") as f:
            f.write((repr([str(x) for x in args])+"\n").encode());f.flush()
            codes[label]=subprocess.run([str(x) for x in args],cwd=out,env=env,stdout=f,stderr=subprocess.STDOUT).returncode
        return codes[label]
    def targeted(label,files):
        dest=e/label;dest.mkdir();script=e/(label+".R")
        env["R15_REPORT"]=str(dest);env["R15_FILTER"]="^("+"|".join(files)+")$"
        script.write_text('''
.libPaths(c(Sys.getenv("R15_LIB"),.libPaths()))
library(INLAvaan)
print(sessionInfo())
stopifnot(normalizePath(find.package("INLAvaan"))==normalizePath(file.path(Sys.getenv("R15_LIB"),"INLAvaan")))
stopifnot(unname(INLAvaan:::engine_lock()[["commit"]])=="fff59840ee530f7fbe805af2bde443df8202e585")
options(inlavaan.native_path=FALSE,inlavaan.native_curvature=FALSE,inlavaan.native_taylor=FALSE)
source(file.path(Sys.getenv("R15_SOURCE"),"research_ledger/tracks/R/R12-validation/reporting.R"))
root<-file.path(Sys.getenv("R15_SOURCE"),"tests/testthat")
r<-testthat::test_dir(root,filter=Sys.getenv("R15_FILTER"),load_package="installed",package="INLAvaan",stop_on_failure=FALSE,stop_on_warning=FALSE)
d<-write_test_report(r,Sys.getenv("R15_REPORT"));print(d)
if(any(d$failed>0|d$error)||!nrow(d))quit(status=2L)
''')
        rc=run(label,["Rscript","--vanilla",script])
        if rc==0:
            import csv
            with (dest/"results.csv").open() as f:rows=list(csv.DictReader(f))
            if {pathlib.Path(x["file"]).name for x in rows}!={"test-"+x+".R" for x in files}:codes[label]=3
        return codes[label]
    try:
        tar=out/"source.tar"
        with tar.open("wb") as f:subprocess.run(["git","-C",str(clone),"archive","--format=tar",PIN],stdout=f,check=True)
        with tarfile.open(tar) as tf:
            for m in tf.getmembers():
                if not (m.isfile() or m.isdir()) or not (src/m.name).resolve().is_relative_to(src):raise ValueError("unsafe archive")
            tf.extractall(src)
        (e/"source.json").write_text(json.dumps(dict(candidate=PIN,archive_sha256=sha(tar),engine="fff59840ee530f7fbe805af2bde443df8202e585",native_CFA="aced9f997beeafa6861b45993b60390d6c3e5266",tests=expected,optional_compat=compat if q.with_compat else []),indent=2))
        if run("aggregation",["Rscript","--vanilla",src/BASE/"R16/test-aggregate.R",src/BASE/"R16/aggregate.R"])!=0:raise RuntimeError("aggregation regression failed")
        if run("reporting",["Rscript","--vanilla",src/BASE/"R12-validation/test-reporting.R",src/BASE/"R12-validation"])!=0:raise RuntimeError("reporting regression failed")
        if run("build",["R","CMD","build","--no-build-vignettes",src])!=0:raise RuntimeError("build failed")
        balls=list(out.glob("INLAvaan_*.tar.gz"))
        if len(balls)!=1:raise ValueError("expected one tarball")
        pkg=balls[0];(e/"built-package.sha256").write_text(sha(pkg)+"  "+pkg.name+"\n")
        if run("install",["R","CMD","INSTALL","--library="+str(lib),pkg])!=0:raise RuntimeError("install failed")
        (e/"installed-files.json").write_text(json.dumps({f.relative_to(lib/"INLAvaan").as_posix():sha(f) for f in sorted((lib/"INLAvaan").rglob("*")) if f.is_file()},indent=2))
        rc=targeted("native-targeted",expected)
        if rc==0 and q.with_compat:targeted("compat-targeted",compat)
    except Exception as ex:
        codes["runner"]=1;(e/"runner-error.txt").write_text(repr(ex))
    finally:
        required=["aggregation","reporting","build","install","native-targeted"]+(["compat-targeted"] if q.with_compat else [])
        ok=all(codes.get(k)==0 for k in required) and not codes.get("runner")
        (e/"status.json").write_text(json.dumps(dict(candidate=PIN,codes=codes,processes_exit_zero=bool(ok),scientific_acceptance=False,central_review_required=True),indent=2))
        (e/"SHA256SUMS").write_text("".join(sha(f)+"  "+f.relative_to(e).as_posix()+"\n" for f in sorted(e.rglob("*")) if f.is_file()))
        zpath=out/"R16-rolling-targeted-return.zip"
        with zipfile.ZipFile(zpath,"w",zipfile.ZIP_DEFLATED) as z:
            for f in sorted(e.rglob("*")):
                if f.is_file():z.write(f,f.relative_to(e).as_posix())
        print(zpath,sha(zpath))
    return 0 if ok else 2
if __name__=="__main__":raise SystemExit(main())
