#!/usr/bin/env python3
"""Minimal retained-install diagnosis and original CFA fixed-point reference. No build/check."""
import argparse,hashlib,json,os,pathlib,shutil,subprocess,zipfile
ORIGINAL="7f8b95097cd15b2b7902438257dcfc6be0fae3c5"
SOURCE="c3ebcee271469c29ef195e913b68a186b511c5fa"
RET="ea14060d63669d214cc306ff0297196fbd9c9ace24e20aec64612b5d731604c7"
CFA="b4abc6843f8c430e3bf83134cd4e1cc561e426f5b916255f88740566ea4f810a"
BASE="research_ledger/tracks/R/"
def sha(b):return hashlib.sha256(b).hexdigest()
def verify(p,expected):
    if sha(p.read_bytes())!=expected:raise ValueError("archive identity mismatch")
    with zipfile.ZipFile(p) as z:
        if z.testzip() is not None:raise ValueError("CRC failure")
        n=z.namelist()
        if len(n)!=len(set(n)):raise ValueError("duplicate archive member")
        pairs=[l.split("  ",1) for l in z.read("SHA256SUMS").decode().splitlines()]
        if len(pairs)!=len({k for h,k in pairs}) or {k for h,k in pairs}|{"SHA256SUMS"}!=set(n):raise ValueError("manifest coverage")
        if not all(sha(z.read(k))==h for h,k in pairs):raise ValueError("manifest mismatch")
        return {k:z.read(k) for k in n}
def main():
    p=argparse.ArgumentParser()
    p.add_argument("clone",type=pathlib.Path);p.add_argument("retained_root",type=pathlib.Path)
    p.add_argument("original_return",type=pathlib.Path);p.add_argument("out",type=pathlib.Path)
    p.add_argument("--phase",choices=["derived","cfa","both"],required=True)
    p.add_argument("--cfa-archive",type=pathlib.Path);p.add_argument("--authorize",action="store_true")
    q=p.parse_args()
    if not q.authorize:p.error("central review and explicit authorization required")
    if q.out.exists():p.error("fresh output required")
    if q.phase in ("cfa","both") and q.cfa_archive is None:p.error("original CFA archive required")
    if not shutil.which("Rscript"):p.error("Rscript required")
    clone=q.clone.resolve();root=q.retained_root.resolve();out=q.out.resolve();out.mkdir()
    e=out/"evidence";e.mkdir();codes={};lib=root/"library"
    def git(*a):return subprocess.check_output(["git","-C",str(clone),*a])
    def source(pin,path,dest):
        if git("rev-parse",pin+"^{commit}").decode().strip()!=pin:raise ValueError("source pin missing")
        data=git("show",pin+":"+path);dest.write_bytes(data)
        return sha(data)
    env=os.environ.copy()
    for k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","VECLIB_MAXIMUM_THREADS"):env[k]="1"
    env["R_LIBS"]=str(lib)+os.pathsep+env.get("R_LIBS","")
    def run(name,args):
        with (e/(name+".log")).open("wb") as f:
            f.write((repr([str(x) for x in args])+"\n").encode());f.flush()
            codes[name]=subprocess.run([str(x) for x in args],cwd=out,env=env,stdout=f,stderr=subprocess.STDOUT).returncode
    try:
        rr=verify(q.original_return.resolve(),RET)
        rec=json.loads(rr["source.json"]);status=json.loads(rr["status.json"])
        if rec["candidate"]!=ORIGINAL or status["codes"]!={"build":0,"install":0,"targeted":2}:raise ValueError("wrong original receipt")
        if sha((root/"candidate-source.tar").read_bytes())!=rec["source_sha256"]:raise ValueError("retained source archive mismatch")
        h,name=rr["built-package.sha256"].decode().strip().split("  ",1)
        if pathlib.PurePath(name).name!=name or sha((root/name).read_bytes())!=h:raise ValueError("retained tarball mismatch")
        installed=lib/"INLAvaan"
        if not installed.is_dir():raise ValueError("retained installed package missing")
        receipt={"original_return_sha256":RET,"original_source":rec,"built_package_sha256":h,"library":str(lib),
            "installed_hashes_observed_now":{f.relative_to(installed).as_posix():sha(f.read_bytes()) for f in sorted(installed.rglob("*")) if f.is_file()},
            "note":"Original R14 install did not record installed-file hashes; observed now, not retroactive cryptographic install attestation.","sources":{}}
        if q.phase in ("derived","both"):
            script=e/"derived-diagnostic.R";patch=e/"utils-compare_mcmc.R"
            receipt["sources"]["derived"]=source(SOURCE,BASE+"R15/derived-diagnostic.R",script)
            receipt["sources"]["overlay"]=source(SOURCE,"R/utils-compare_mcmc.R",patch)
            run("derived",["Rscript","--vanilla",script,lib,patch,e/"derived"])
        if q.phase in ("cfa","both"):
            ca=verify(q.cfa_archive.resolve(),CFA);table=e/"fixed_points.tsv";table.write_bytes(ca["fixed_points.tsv"])
            receipt["cfa_original_sha256"]=CFA;receipt["cfa_table_sha256"]=sha(table.read_bytes())
            script=e/"r13-cfa-reference.R"
            receipt["sources"]["cfa"]=source(ORIGINAL,BASE+"R13-evidence/r13-cfa-reference.R",script)
            run("cfa",["Rscript","--vanilla",script,"C",clone,lib,table,e/"cfa",ORIGINAL])
        (e/"receipt.json").write_text(json.dumps(receipt,indent=2))
    except Exception as ex:
        codes["runner"]=1;(e/"runner-error.txt").write_text(repr(ex))
    finally:
        required=["derived","cfa"] if q.phase=="both" else [q.phase]
        ok=all(codes.get(k)==0 for k in required) and not codes.get("runner")
        (e/"status.json").write_text(json.dumps(dict(candidate=ORIGINAL,overlay=SOURCE,phase=q.phase,codes=codes,
            processes_exit_zero=bool(ok),scientific_acceptance=False,central_review_required=True),indent=2))
        (e/"SHA256SUMS").write_text("".join(sha(f.read_bytes())+"  "+f.relative_to(e).as_posix()+"\n" for f in sorted(e.rglob("*")) if f.is_file()))
        zp=out/("R15-retained-"+q.phase+"-return.zip")
        with zipfile.ZipFile(zp,"w",zipfile.ZIP_DEFLATED) as z:
            for f in sorted(e.rglob("*")):
                if f.is_file():z.write(f,f.relative_to(e).as_posix())
        print(zp,sha(zp.read_bytes()))
    return 0 if ok else 2
if __name__=="__main__":raise SystemExit(main())
