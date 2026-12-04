#!/usr/bin/env python3
"""R15 receiving recovery; verified retained libraries, no build/install/refit."""
import argparse,hashlib,json,os,pathlib,subprocess,zipfile
PIN="97107cc20e86f9ae087c594e7499e93f3a231b19"
U="8fcb845eadd12f62583d49e241dcd39152c3bdf2"
C="7f8b95097cd15b2b7902438257dcfc6be0fae3c5"
R="research_ledger/tracks/R/R15-followup/"
RET="bc2f25d25f066763b95db0976e43e8c3607b0ecf83848986972bec51d96b2261"
W1="01d56d845c4c0c5e2c0f267870cf2c77ee6758e5bb2aecde8a7f3e1537969aa2"
CFA="b4abc6843f8c430e3bf83134cd4e1cc561e426f5b916255f88740566ea4f810a"
TABLE="83cc55643a71770e0c5be0ed603782f6abe08509aa7879b64f13b44f0e981927"
def sha(b):return hashlib.sha256(b).hexdigest()
def readzip(p,expected):
    if sha(p.read_bytes())!=expected:raise ValueError("archive identity "+str(p))
    with zipfile.ZipFile(p) as z:
        if z.testzip() is not None:raise ValueError("CRC")
        names=z.namelist()
        pairs=[l.split("  ",1) for l in z.read("SHA256SUMS").decode().splitlines()]
        if len(names)!=len(set(names)) or len(pairs)!=len({n for h,n in pairs}) or {n for h,n in pairs}|{"SHA256SUMS"}!=set(names):raise ValueError("manifest coverage")
        data={n:z.read(n) for n in names}
        if any(sha(data[n])!=h for h,n in pairs):raise ValueError("manifest hash")
    return data
def main():
    a=argparse.ArgumentParser()
    a.add_argument("clone",type=pathlib.Path)
    a.add_argument("library",type=pathlib.Path)
    a.add_argument("archive",type=pathlib.Path)
    a.add_argument("out",type=pathlib.Path)
    a.add_argument("--phase",required=True,choices=["cfa-diagnose","cfa-resume","mediation"])
    a.add_argument("--cfa-archive",type=pathlib.Path)
    a.add_argument("--upstream",type=pathlib.Path)
    a.add_argument("--authorize",action="store_true")
    q=a.parse_args()
    if not q.authorize:a.error("central authorization required")
    if q.out.exists():a.error("fresh output required")
    clone=q.clone.resolve();lib=q.library.resolve();out=q.out.resolve();out.mkdir();e=out/"evidence";e.mkdir()
    codes={}
    def git(repo,*args):return subprocess.check_output(["git","-C",str(repo),*args])
    def source(repo,pin,path,dst):
        if git(repo,"rev-parse",pin+"^{commit}").decode().strip()!=pin:raise ValueError("missing immutable pin")
        b=git(repo,"show",pin+":"+path);dst.write_bytes(b);return sha(b)
    def installed(expected):
        pkg=lib/"INLAvaan"
        got={f.relative_to(pkg).as_posix():sha(f.read_bytes()) for f in sorted(pkg.rglob("*")) if f.is_file()}
        if got!=expected:raise ValueError("retained installed package differs from returned receipt")
        return got
    env=os.environ.copy()
    for k in ["OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"]:env[k]="1"
    env["R_LIBS"]=str(lib)+os.pathsep+env.get("R_LIBS","")
    def run(label,args):
        with (e/(label+".log")).open("wb") as f:
            f.write((repr([str(x) for x in args])+"\n").encode());f.flush()
            codes[label]=subprocess.run([str(x) for x in args],cwd=out,env=env,stdout=f,stderr=subprocess.STDOUT).returncode
    try:
        rec={"phase":q.phase,"source":PIN,"library":str(lib),"archive_sha256":sha(q.archive.read_bytes()),"source_hashes":{}}
        if q.phase.startswith("cfa"):
            if q.cfa_archive is None:raise ValueError("original CFA archive required")
            data=readzip(q.archive,RET);ca=readzip(q.cfa_archive,CFA)
            receipt=json.loads(data["receipt.json"]);status=json.loads(data["status.json"])
            if status["candidate"]!=C or status["codes"]!={"derived":0,"cfa":1}:raise ValueError("historical identity")
            rec["installed"]=installed(receipt["installed_hashes_observed_now"])
            if sha(ca["fixed_points.tsv"])!=TABLE or ca["fixed_points.tsv"]!=data["fixed_points.tsv"]:raise ValueError("fixed point table identity")
            table=e/"fixed_points.tsv";table.write_bytes(ca["fixed_points.tsv"])
            script=e/"cfa-resume.R";rec["source_hashes"]["cfa"]=source(clone,PIN,R+"cfa-resume.R",script)
            env["R15_CFA_PHASE"]="diagnose" if q.phase=="cfa-diagnose" else "resume"
            (e/"accepted-original-six.tsv").write_bytes(data["cfa/results.tsv"])
            rec["original_arithmetic_archive"]=CFA;rec["table_sha256"]=TABLE
            (e/"receipt.json").write_text(json.dumps(rec,indent=2))
            run("cfa",["Rscript","--vanilla",script,"C",clone,lib,table,e/"cfa",C])
            if codes["cfa"]==0 and q.phase=="cfa-resume":
                import csv
                with (e/"cfa/results.tsv").open() as f:rows=list(csv.DictReader(f,delimiter="\t"))
                if [int(x["case"]) for x in rows]!=list(range(7,37)) or any(x["status"]!="PASS" for x in rows):codes["cfa"]=3
        else:
            if q.upstream is None:raise ValueError("exact upstream clone required")
            data=readzip(q.archive,W1);src=json.loads(data["source.json"]);status=json.loads(data["status.json"])
            if src["upstream"]!=U or src["engine_lock"]!="fff59840ee530f7fbe805af2bde443df8202e585" or not status["processes_exit_zero"]:raise ValueError("wrong W1 source or execution")
            rec["installed"]=installed(json.loads(data["installed-files.json"]))
            script=e/"mediation-presentation.R";rec["source_hashes"]["recovery"]=source(clone,PIN,R+"mediation-presentation.R",script)
            up=q.upstream.resolve()
            common=e/"_common.R";rec["source_hashes"]["common"]=source(up,U,"vignettes/_common.R",common)
            article=e/"mediation.qmd";rec["source_hashes"]["article"]=source(up,U,"vignettes/mediation.qmd",article)
            lines=article.read_text().splitlines()
            for start,end,name in [(138,152,"source95.R"),(168,171,"source90.R")]:
                # Original capture retained the exact fence content.
                b=data["W1/WEB-vignettes-mediation-qmd-code_block-"+str(start)+"/original-chunk.R"]
                assert b.decode().splitlines()==lines[start:end-1]
                (e/name).write_bytes(b);rec["source_hashes"][name]=sha(b)
            saved=e/"mediation-private-fit.rds"
            saved.write_bytes(data["W1/WEB-vignettes-mediation-qmd-code_block-119/expr-0002-fit/private-fit.rds"])
            rec["saved_fit_sha256"]=sha(saved.read_bytes())
            # Keep the input RDS in the immutable original archive, not duplicate in return.
            (e/"receipt.json").write_text(json.dumps(rec,indent=2))
            try:run("mediation",["Rscript","--vanilla",script,lib,saved,e/"source95.R",e/"source90.R",e/"presentation"])
            finally:saved.unlink()
    except Exception as ex:
        codes["runner"]=1;(e/"runner-error.txt").write_text(repr(ex))
    finally:
        label="cfa" if q.phase.startswith("cfa") else "mediation"
        ok=codes.get(label)==0 and not codes.get("runner")
        (e/"status.json").write_text(json.dumps(dict(phase=q.phase,source=PIN,codes=codes,process_exit_zero=bool(ok),scientific_acceptance=False,central_review_required=True),indent=2))
        (e/"SHA256SUMS").write_text("".join(sha(f.read_bytes())+"  "+f.relative_to(e).as_posix()+"\n" for f in sorted(e.rglob("*")) if f.is_file()))
        dest=out/("R15-"+q.phase+"-return.zip")
        with zipfile.ZipFile(dest,"w",zipfile.ZIP_DEFLATED) as z:
            for f in sorted(e.rglob("*")):
                if f.is_file():z.write(f,f.relative_to(e).as_posix())
        print(dest,sha(dest.read_bytes()))
    return 0 if ok else 2
if __name__=="__main__":raise SystemExit(main())
