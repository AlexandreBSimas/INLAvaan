#!/usr/bin/env python3
"""R13 targeted recovery proposal. Explicit central authorization; no full check or network."""
import argparse,hashlib,json,os,pathlib,shutil,subprocess,tarfile,zipfile,re

CANDIDATE="7f8b95097cd15b2b7902438257dcfc6be0fae3c5"
ORIGINAL="78422dde404023aeae8d0071d0f7754c5106615a"
UPSTREAM="bc4dad12291ed365c68eb87179b10eb858a93b1d"
RETURN_SHA="d41b0b018edfa685dd302716c04575125cae72039085392021459a9307b9b81c"
CFA_SHA="b4abc6843f8c430e3bf83134cd4e1cc561e426f5b916255f88740566ea4f810a"
BASE=pathlib.Path("research_ledger/tracks/R")

def sha(path):
    h=hashlib.sha256()
    with path.open("rb") as f:
        for b in iter(lambda:f.read(1048576),b""): h.update(b)
    return h.hexdigest()

def verify_zip(path,expected):
    if sha(path)!=expected: raise ValueError("archive SHA mismatch")
    with zipfile.ZipFile(path) as z:
        if z.testzip() is not None: raise ValueError("CRC failure")
        names=z.namelist()
        if len(set(names))!=len(names): raise ValueError("duplicate archive entries")
        for n in names:
            q=pathlib.PurePosixPath(n)
            if q.is_absolute() or ".." in q.parts or "\\" in n: raise ValueError("unsafe name")
        rows=z.read("SHA256SUMS").decode().splitlines()
        seen=set()
        for row in rows:
            m=re.fullmatch(r"([0-9a-f]{64})  (.+)",row)
            if not m: raise ValueError("bad manifest")
            h,n=m.groups()
            if n in seen or hashlib.sha256(z.read(n)).hexdigest()!=h: raise ValueError("manifest hash mismatch")
            seen.add(n)
        if seen|{"SHA256SUMS"}!=set(names): raise ValueError("unlisted member")
        return {n:z.read(n) for n in names}

def git(clone,*a):
    return subprocess.check_output(["git","-C",str(clone),*a],text=True).strip()

def archive(clone,pin,tar,src):
    if git(clone,"rev-parse",pin+"^{commit}")!=pin: raise ValueError("missing exact source")
    with tar.open("wb") as f:
        subprocess.run(["git","-C",str(clone),"archive","--format=tar",pin],stdout=f,check=True)
    src.mkdir()
    with tarfile.open(tar) as tf:
        for m in tf.getmembers():
            if not (m.isfile() or m.isdir()) or not (src/m.name).resolve().is_relative_to(src):
                raise ValueError("unsafe archive entry")
        tf.extractall(src)

def main():
    a=argparse.ArgumentParser()
    a.add_argument("clone",type=pathlib.Path);a.add_argument("out",type=pathlib.Path)
    a.add_argument("--phase",choices=["targeted"],required=True)
    a.add_argument("--authorize",action="store_true")
    a.add_argument("--r12-root",type=pathlib.Path)
    a.add_argument("--r12-return",type=pathlib.Path)
    a.add_argument("--cfa-archive",type=pathlib.Path)
    a.add_argument("--upstream-clone",type=pathlib.Path)
    a.add_argument("--upstream-library",type=pathlib.Path)
    a.add_argument("--upstream-receipt",type=pathlib.Path)
    q=a.parse_args()
    if not q.authorize: a.error("central approval of exact phase and source required")
    if q.out.exists(): a.error("fresh output required")
    for name in ("R","Rscript","git"):
        if not shutil.which(name): a.error("missing "+name)
    if q.phase=="diagnosis" and not q.r12_root: a.error("retain original R12 run root; no automatic rebuild")
    if any([q.upstream_clone,q.upstream_library,q.upstream_receipt]) and not all([q.upstream_clone,q.upstream_library,q.upstream_receipt,q.cfa_archive]):
        a.error("U fixture requires clone, library, receipt, CFA archive")
    if q.phase=="diagnosis" and q.cfa_archive: a.error("CFA belongs to targeted phase")
    clone=q.clone.resolve();out=q.out.resolve();out.mkdir()
    e=out/"evidence";e.mkdir();src=out/"source"
    codes={};env=os.environ.copy()
    for k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","VECLIB_MAXIMUM_THREADS"):env[k]="1"
    env["NOT_CRAN"]="true"
    def run(label,args,cwd=out):
        with (e/(label+".log")).open("wb") as f:
            f.write((repr([str(x) for x in args])+"\n").encode());f.flush()
            codes[label]=subprocess.run([str(x) for x in args],cwd=cwd,env=env,stdout=f,stderr=subprocess.STDOUT).returncode
        return codes[label]
    try:
        archive(clone,CANDIDATE,out/"candidate-source.tar",src)
        scripts=src/BASE/"R13-recovery"
        (e/"source.json").write_text(json.dumps(dict(candidate=CANDIDATE,original=ORIGINAL,phase=q.phase,
           source_sha256=sha(out/"candidate-source.tar")),indent=2))
        if q.phase=="diagnosis":
            root=q.r12_root.resolve()
            ret=(q.r12_return or root/"R12-return.zip").resolve()
            evidence=verify_zip(ret,RETURN_SHA)
            if len(evidence)!=18: raise ValueError("expected 17 manifest entries plus manifest")
            r12=json.loads(evidence["source.json"])
            if r12["commit"]!=ORIGINAL or r12["mode"]!="both": raise ValueError("R12 source/mode mismatch")
            if sha(root/"pinned-source.tar")!=r12["archive_sha256"]: raise ValueError("original source archive mismatch")
            th,tn=evidence["built-package.sha256"].decode().strip().split("  ",1)
            if pathlib.PurePath(tn).name!=tn or sha(root/tn)!=th: raise ValueError("original package tarball mismatch")
            lib=root/"library"
            package=lib/"INLAvaan"
            if not package.is_dir():raise ValueError("original installed library missing")
            # Original install provenance is based on retained run root and
            # archived install log, not a previously recorded DLL hash.
            (e/"r12-receipt.json").write_text(json.dumps(dict(return_sha=sha(ret),source=r12,package_tar_sha=th,
              library=str(lib),installed_hashes={f.relative_to(package).as_posix():sha(f)
                for f in sorted(package.rglob("*")) if f.is_file()}),indent=2))
            run("diamond",["Rscript","--vanilla",scripts/"diamond-diagnostic.R",lib,e/"diamond"])
            run("compiler-config",["Rscript","--vanilla",scripts/"compiler-config.R",e/"compiler"])
            run("minimal-compiler",["Rscript","--vanilla",scripts/"minimal-flag-probe.R",e/"minimal-compiler"])
        else:
            lib=out/"library";lib.mkdir()
            env["R_LIBS"]=str(lib)+os.pathsep+env.get("R_LIBS","")
            env.update(R13_LIB=str(lib),R13_SOURCE=str(src),R13_EVIDENCE=str(e),R14_EVIDENCE=str(e))
            if run("build",["R","CMD","build","--no-build-vignettes",src])!=0:raise RuntimeError("build failed")
            tarballs=list(out.glob("INLAvaan_*.tar.gz"))
            if len(tarballs)!=1:raise ValueError("expected one tarball")
            tar=tarballs[0];(e/"built-package.sha256").write_text(sha(tar)+"  "+tar.name+"\n")
            if run("install",["R","CMD","INSTALL","--library="+str(lib),tar])!=0:raise RuntimeError("install failed")
            target=e/"targeted.R"
            target.write_text(''' .libPaths(c(Sys.getenv("R13_LIB"),.libPaths()))
options(inlavaan.native_path=FALSE,inlavaan.native_curvature=FALSE,inlavaan.native_taylor=FALSE)
library(INLAvaan)
print(sessionInfo())
stopifnot(normalizePath(find.package("INLAvaan"))==normalizePath(file.path(Sys.getenv("R13_LIB"),"INLAvaan")))
source(file.path(Sys.getenv("R13_SOURCE"),"research_ledger","tracks","R","R12-validation","reporting.R"))
root<-file.path(Sys.getenv("R13_SOURCE"),"tests","testthat")
expected<-c("engine-adapter","r11-target","r12-abi","r13-provenance","r13-grid","r13-cfa","r10-serialization","interface")
r<-testthat::test_dir(root,filter=paste0("^(",paste(expected,collapse="|"),")$"),load_package="installed",package="INLAvaan",stop_on_failure=FALSE,stop_on_warning=FALSE)
d<-write_test_report(r,Sys.getenv("R13_EVIDENCE"));print(d)
if(!setequal(basename(d$file),paste0("test-",expected,".R")) || any(d$failed>0|d$error) || any(d$passed<0))quit(status=2L)
# Warnings/skips separately reviewed; no automatic acceptance of scientific warnings.
''')
            run("targeted",["Rscript","--vanilla",target])
            if q.cfa_archive:
                a=verify_zip(q.cfa_archive.resolve(),CFA_SHA)
                table=e/"fixed_points.tsv";table.write_bytes(a["fixed_points.tsv"])
                fixture=src/BASE/"R13-evidence"/"r13-cfa-reference.R"
                run("cfa-C",["Rscript","--vanilla",fixture,"C",clone,lib,table,e/"cfa-C",CANDIDATE])
                if q.upstream_clone:
                    # Independent exact-U installed library receipt required.
                    shutil.copyfile(q.upstream_receipt,e/"U-install-receipt")
                    run("cfa-U",["Rscript","--vanilla",fixture,"U",q.upstream_clone.resolve(),q.upstream_library.resolve(),table,e/"cfa-U"])
    except Exception as ex:
        codes["runner"]=1;(e/"runner-error.txt").write_text(repr(ex))
    finally:
        required=["diamond","compiler-config","minimal-compiler"] if q.phase=="diagnosis" else ["build","install","targeted"]
        if q.cfa_archive: required+=["cfa-C"]+(["cfa-U"] if q.upstream_clone else [])
        ok=all(codes.get(k)==0 for k in required) and not codes.get("runner",0)
        (e/"status.json").write_text(json.dumps(dict(phase=q.phase,candidate=CANDIDATE,original=ORIGINAL,codes=codes,
            processes_exit_zero=ok,scientific_acceptance=False,central_review_required=True),indent=2))
        (e/"SHA256SUMS").write_text("".join(sha(f)+"  "+f.relative_to(e).as_posix()+"\n" for f in sorted(e.rglob("*")) if f.is_file()))
        zpath=out/("R14-recovery-"+q.phase+"-return.zip")
        with zipfile.ZipFile(zpath,"w",zipfile.ZIP_DEFLATED) as z:
            for f in sorted(e.rglob("*")):
                if f.is_file():z.write(f,f.relative_to(e).as_posix())
        print("Return:",zpath,sha(zpath))
    return 0 if ok else 2
if __name__=="__main__":raise SystemExit(main())
