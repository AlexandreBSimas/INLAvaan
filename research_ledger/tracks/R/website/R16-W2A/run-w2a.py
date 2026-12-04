#!/usr/bin/env python3
"""Source-pinned isolated W2A reference capture. No builds, no automatic dispatch."""
import argparse,hashlib,json,os,pathlib,subprocess,tarfile,zipfile
U="8fcb845eadd12f62583d49e241dcd39152c3bdf2"
CAP="7015fc383cd6ddfb692466cf2df175a45aa10379"
W1="01d56d845c4c0c5e2c0f267870cf2c77ee6758e5bb2aecde8a7f3e1537969aa2"
SCRIPT="research_ledger/tracks/R/website/R16-W2A/capture.R"
def sha(b):return hashlib.sha256(b).hexdigest()
def main():
    a=argparse.ArgumentParser()
    for x in ["clone","upstream","library","w1_return","out"]:a.add_argument(x,type=pathlib.Path)
    a.add_argument("--article",choices=["growth","composites","missing","all"],required=True)
    a.add_argument("--authorize",action="store_true")
    q=a.parse_args()
    if not q.authorize:a.error("central authorization required")
    if q.out.exists():a.error("fresh output required")
    clone=q.clone.resolve();up=q.upstream.resolve();lib=q.library.resolve();out=q.out.resolve()
    out.mkdir();e=out/"evidence";e.mkdir();src=out/"upstream-source";src.mkdir()
    cases=["growth","composites","missing"] if q.article=="all" else [q.article]
    codes={}
    def git(repo,*args):return subprocess.check_output(["git","-C",str(repo),*args])
    try:
        if sha(q.w1_return.read_bytes())!=W1:raise ValueError("wrong W1 archive")
        with zipfile.ZipFile(q.w1_return) as z:
            pairs=[l.split("  ",1) for l in z.read("SHA256SUMS").decode().splitlines()]
            names=z.namelist()
            if z.testzip() is not None or len(names)!=len(set(names)) or len(pairs)!=5784 or len({n for h,n in pairs})!=len(pairs) or {n for h,n in pairs}|{"SHA256SUMS"}!=set(names) or any(sha(z.read(n))!=h for h,n in pairs):raise ValueError("W1 evidence mismatch")
            expected=json.loads(z.read("installed-files.json"))
            if json.loads(z.read("source.json"))["upstream"]!=U or not json.loads(z.read("status.json"))["processes_exit_zero"]:raise ValueError("wrong W1 execution")
        pkg=lib/"INLAvaan"
        got={f.relative_to(pkg).as_posix():sha(f.read_bytes()) for f in sorted(pkg.rglob("*")) if f.is_file()}
        if got!=expected:raise ValueError("installed W1 receipt mismatch")
        for repo,pin in [(clone,CAP),(up,U)]:
            if git(repo,"rev-parse",pin+"^{commit}").decode().strip()!=pin:raise ValueError("missing exact source")
        script=e/"capture.R";script.write_bytes(git(clone,"show",CAP+":"+SCRIPT))
        tar=out/"source.tar"
        with tar.open("wb") as f:subprocess.run(["git","-C",str(up),"archive","--format=tar",U],stdout=f,check=True)
        with tarfile.open(tar) as tf:
            for m in tf.getmembers():
                if not(m.isfile() or m.isdir()) or not (src/m.name).resolve().is_relative_to(src):raise ValueError("unsafe archive")
            tf.extractall(src)
        (e/"source.json").write_text(json.dumps(dict(upstream=U,capture_source=CAP,capture_sha256=sha(script.read_bytes()),source_archive_sha256=sha(tar.read_bytes()),original_W1=W1,installed=got,articles=cases,scope="instrumented private W2A; no rebuild, MCMC or LOO"),indent=2))
        env=os.environ.copy()
        for k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"):env[k]="1"
        env["R_LIBS"]=str(lib)+os.pathsep+env.get("R_LIBS","")
        for case in cases:
            # Separate process, not just a new environment or RNG reset.
            args=["Rscript","--vanilla",script,up,src,lib,e/case,case]
            with (e/(case+".log")).open("wb") as f:
                f.write((repr([str(x) for x in args])+"\n").encode());f.flush()
                codes[case]=subprocess.run([str(x) for x in args],cwd=out,env=env,stdout=f,stderr=subprocess.STDOUT).returncode
    except Exception as ex:
        codes["runner"]=1;(e/"runner-error.txt").write_text(repr(ex))
    finally:
        ok=all(codes.get(c)==0 for c in cases) and not codes.get("runner")
        (e/"status.json").write_text(json.dumps(dict(upstream=U,capture_source=CAP,codes=codes,articles=cases,processes_exit_zero=bool(ok),scientific_acceptance=False,central_review_required=True,redistribution="PRIVATE_REVIEW"),indent=2))
        (e/"SHA256SUMS").write_text("".join(sha(f.read_bytes())+"  "+f.relative_to(e).as_posix()+"\n" for f in sorted(e.rglob("*")) if f.is_file()))
        dest=out/("R16-W2A-"+q.article+"-private-return.zip")
        with zipfile.ZipFile(dest,"w",zipfile.ZIP_DEFLATED) as z:
            for f in sorted(e.rglob("*")):
                if f.is_file():z.write(f,f.relative_to(e).as_posix())
        print(dest,sha(dest.read_bytes()))
    return 0 if ok else 2
if __name__=="__main__":raise SystemExit(main())
