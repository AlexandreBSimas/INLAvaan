#!/usr/bin/env python3
"""R17 read-only retained compatibility or missing reference continuation; central approval."""
import argparse,csv,hashlib,json,os,pathlib,shutil,subprocess,tarfile,zipfile
C="7030c047ec3d565b43d306161632b85ee31ed653"
U="8fcb845eadd12f62583d49e241dcd39152c3bdf2"
ROLL="3d75bd4c0a8c85d9dd4a4bcc533e02408788ae56a91020f807603eecf3aa15fa"
W2="41474aa6ad81e6ad323d42cbcac14da8f67a4c2aa589fd5b8f9acd45d6e147d0"
W1="01d56d845c4c0c5e2c0f267870cf2c77ee6758e5bb2aecde8a7f3e1537969aa2"
FIT="526de67f15740424a5c7904713d48b7ee735a47e3053e53745ab39f4f85a88e4"
BASE="research_ledger/tracks/R/"
def sha(b):return hashlib.sha256(b).hexdigest()
def verified(path,digest):
    if sha(path.read_bytes())!=digest:raise ValueError("archive SHA mismatch")
    with zipfile.ZipFile(path) as z:
        names=z.namelist();pairs=[l.split("  ",1) for l in z.read("SHA256SUMS").decode().splitlines()]
        if len(names)!=len(set(names)) or len(pairs)!=len({n for h,n in pairs}) or {n for h,n in pairs}|{"SHA256SUMS"}!=set(names) or z.testzip():raise ValueError("archive coverage/CRC")
        if any(pathlib.PurePosixPath(n).is_absolute() or ".." in pathlib.PurePosixPath(n).parts or "\\" in n for n in names):raise ValueError("unsafe name")
        d={n:z.read(n) for n in names}
        if any(sha(d[n])!=h for h,n in pairs):raise ValueError("manifest mismatch")
        return d
def main():
    p=argparse.ArgumentParser()
    p.add_argument("clone",type=pathlib.Path);p.add_argument("retained",type=pathlib.Path);p.add_argument("archive",type=pathlib.Path);p.add_argument("out",type=pathlib.Path)
    p.add_argument("--phase",required=True,choices=["compat","full-check","missing"])
    p.add_argument("--source",required=True,help="exact centrally approved R17 capture commit")
    p.add_argument("--upstream",type=pathlib.Path);p.add_argument("--w1-return",type=pathlib.Path)
    p.add_argument("--compat-return",type=pathlib.Path);p.add_argument("--accepted-compat-sha")
    p.add_argument("--authorize",action="store_true");a=p.parse_args()
    if not a.authorize:p.error("central authorization required")
    if a.out.exists():p.error("fresh output required")
    if len(a.source)!=40 or any(x not in "0123456789abcdef" for x in a.source):p.error("exact source required")
    if a.phase=="full-check" and not(a.compat_return and a.accepted_compat_sha):p.error("central accepted broader compatibility receipt required")
    if a.phase=="missing" and not(a.upstream and a.w1_return):p.error("original W1 return and upstream clone required")
    clone=a.clone.resolve();ret=a.retained.resolve();out=a.out.resolve();lib=ret/"library";out.mkdir();e=out/"evidence";e.mkdir();codes={}
    def git(repo,*args):return subprocess.check_output(["git","-C",str(repo),*args])
    def unpack(tar,src):
        src.mkdir()
        with tarfile.open(tar) as tf:
            for m in tf.getmembers():
                if not(m.isfile() or m.isdir()) or not (src/m.name).resolve().is_relative_to(src):raise ValueError("unsafe tar")
            tf.extractall(src)
    def files():
        pkg=lib/"INLAvaan";return {f.relative_to(pkg).as_posix():sha(f.read_bytes()) for f in sorted(pkg.rglob("*")) if f.is_file()}
    env=os.environ.copy()
    for k in ["OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","VECLIB_MAXIMUM_THREADS"]:env[k]="1"
    env.update(NOT_CRAN="true",R_LIBS=str(lib)+os.pathsep+env.get("R_LIBS",""))
    def run(label,args):
        with (e/(label+".log")).open("wb") as f:
            f.write((repr([str(x) for x in args])+"\n").encode());f.flush()
            codes[label]=subprocess.run([str(x) for x in args],cwd=out,env=env,stdout=f,stderr=subprocess.STDOUT).returncode
    try:
        if git(clone,"rev-parse",a.source+"^{commit}").decode().strip()!=a.source:raise ValueError("missing approved source")
        if a.phase!="missing":
            d=verified(a.archive,ROLL);srcj=json.loads(d["source.json"]);st=json.loads(d["status.json"])
            assert srcj["candidate"]==C and st["processes_exit_zero"] and st["candidate"]==C
            expected=json.loads(d["installed-files.json"]);assert len(expected)==56 and files()==expected
            tar=ret/"source.tar";assert sha(tar.read_bytes())==srcj["archive_sha256"]
            h,n=d["built-package.sha256"].decode().strip().split("  ",1);assert pathlib.PurePath(n).name==n
            pkg=ret/n;assert sha(pkg.read_bytes())==h
            (e/"receipt.json").write_text(json.dumps(dict(candidate=C,original_return_sha256=ROLL,source_archive_sha256=srcj["archive_sha256"],built_package_sha256=h,installed=expected,phase=a.phase),indent=2))
            if a.phase=="compat":
                src=out/"source";unpack(tar,src)
                # The original tarball and retained installation remain untouched.
                wanted=["deprecate","deprecation","diagnostics","predict","multilevel"]
                env.update(R15_LIB=str(lib),R15_SOURCE=str(src),R15_REPORT=str(e),R15_FILTER="^("+"|".join(wanted)+")$")
                script=e/"compat.R";script.write_bytes(d["native-targeted.R"])
                run("compat",["Rscript","--vanilla",script])
                if codes["compat"]==0:
                    with (e/"results.csv").open() as f:rows=list(csv.DictReader(f))
                    if {pathlib.Path(x["file"]).name for x in rows}!={"test-"+x+".R" for x in wanted}:codes["compat"]=3
            else:
                # Only after separate central review of exact compatible result.
                c=verified(a.compat_return,a.accepted_compat_sha);s=json.loads(c["status.json"])
                assert s["phase"]=="compat" and s["candidate"]==C and s["codes"].get("compat")==0
                # Check installs in a fresh check directory; no rebuild of tar.
                env.pop("NOT_CRAN",None)
                run("full-check",["R","CMD","check","--as-cran","--no-manual",pkg])
                ck=out/"INLAvaan.Rcheck"
                if ck.exists():
                    for f in ck.rglob("*"):
                        if f.is_file() and (f.suffix in (".log",".out",".Rout",".fail",".txt") or f.name.endswith(".Rout.fail")):
                            dest=e/"check-logs"/f.relative_to(ck);dest.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(f,dest)
            if files()!=expected:raise ValueError("retained installation changed")
        else:
            d=verified(a.archive,W2);w=verified(a.w1_return,W1);s=json.loads(d["source.json"])
            assert s["upstream"]==U and s["original_W1"]==W1 and s["installed"]==json.loads(w["installed-files.json"]) and files()==s["installed"]
            up=a.upstream.resolve();tar=out/"upstream.tar"
            assert git(up,"rev-parse",U+"^{commit}").decode().strip()==U
            with tar.open("wb") as f:subprocess.run(["git","-C",str(up),"archive","--format=tar",U],stdout=f,check=True)
            assert sha(tar.read_bytes())==s["source_archive_sha256"]
            src=out/"upstream-source";unpack(tar,src);old=out/"retained-fit-input";old.mkdir()
            prefix="missing/WEB-vignettes-articles-missing-qmd-code_block-"
            b=d[prefix+"54/expr-0001-fit/private-fit.rds"];assert sha(b)==FIT and b==d[prefix+"54/expr-0003-fit/private-fit.rds"]
            (old/"private-fit.rds").write_bytes(b)
            for j in (24,54):(old/("rng-after-"+str(j)+".rds")).write_bytes(d[prefix+str(j)+"/rng-after.rds"])
            cap=e/"capture.R";cap.write_bytes(git(clone,"show",a.source+":"+BASE+"R17/missing-recovery.R"))
            (e/"receipt.json").write_text(json.dumps(dict(upstream=U,source=a.source,source_archive_sha256=s["source_archive_sha256"],original_W2=W2,original_W1=W1,listwise_fit_sha256=FIT,capture_sha256=sha(cap.read_bytes()),installed=s["installed"]),indent=2))
            run("missing",["Rscript","--vanilla",cap,up,src,lib,e/"missing","missing",old])
            if files()!=s["installed"]:raise ValueError("retained installation changed")
    except Exception as ex:codes["runner"]=1;(e/"runner-error.txt").write_text(repr(ex))
    finally:
        ok=codes.get(a.phase)==0 and not codes.get("runner")
        (e/"status.json").write_text(json.dumps(dict(phase=a.phase,candidate=C,source=a.source,codes=codes,processes_exit_zero=bool(ok),scientific_acceptance=False,central_review_required=True),indent=2))
        (e/"SHA256SUMS").write_text("".join(sha(f.read_bytes())+"  "+f.relative_to(e).as_posix()+"\n" for f in sorted(e.rglob("*")) if f.is_file()))
        zpath=out/("R17-"+a.phase+"-return.zip")
        with zipfile.ZipFile(zpath,"w",zipfile.ZIP_DEFLATED) as z:
            for f in sorted(e.rglob("*")):
                if f.is_file():z.write(f,f.relative_to(e).as_posix())
        print(zpath,sha(zpath.read_bytes()))
    return 0 if ok else 2
if __name__=="__main__":raise SystemExit(main())
