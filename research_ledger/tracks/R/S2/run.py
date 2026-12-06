#!/usr/bin/env python3
"""Bounded fresh public-data benchmark. No sealed runners or private inputs."""
import argparse,csv,json,os,pathlib,platform,statistics,subprocess,sys,time,hashlib,shutil
OLD="0cb709fd1e7afb8fa07e9977718beadd6d87a3ed"
UP="a3fd8ffa1c8d72ef53dafc58f5c711f840db072f"
HERE=pathlib.Path(__file__).resolve().parent
def main():
    p=argparse.ArgumentParser()
    p.add_argument("--repo",required=True,type=pathlib.Path)
    p.add_argument("--out",required=True,type=pathlib.Path)
    p.add_argument("--deps",type=pathlib.Path)
    p.add_argument("--core-dir",required=True,type=pathlib.Path)
    p.add_argument("--repetitions",type=int,default=2,choices=range(2,6))
    p.add_argument("--batches",type=int,default=3,choices=range(1,6))
    args=p.parse_args()
    root=args.out.resolve();root.mkdir(parents=True,exist_ok=False)
    repo=args.repo.resolve()
    env=os.environ.copy()
    for k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS",
              "BLIS_NUM_THREADS","VECLIB_MAXIMUM_THREADS","RCPP_PARALLEL_NUM_THREADS"):
        env[k]="1"
    if args.deps:
        dep=args.deps.resolve()
        if not dep.is_dir(): raise SystemExit("missing dependency library")
        env["R_LIBS"]=str(dep)+os.pathsep+env.get("R_LIBS","")
    env["R_PROFILE_USER"]=os.devnull;env["R_ENVIRON_USER"]=os.devnull
    def run(cmd,log,timeout=600):
        with open(log,"w") as f:
            f.write(repr([str(x) for x in cmd])+"\n");f.flush()
            try:
                return subprocess.run([str(x) for x in cmd],env=env,stdout=f,
                                      stderr=subprocess.STDOUT,timeout=timeout).returncode
            except (OSError,subprocess.TimeoutExpired) as e:
                f.write("\n"+repr(e)+"\n");return 124
    def output(cmd):
        return subprocess.check_output([str(x) for x in cmd],env=env,text=True).strip()
    head=output(["git","-C",repo,"rev-parse","HEAD"])
    manifest={"candidate":head,"repaired_rcpp":OLD,"upstream":UP,
              "platform":platform.platform(),"processor":platform.processor(),
              "threads":1,"repetitions":args.repetitions,
              "worker_sha256":hashlib.sha256((HERE/"worker.R").read_bytes()).hexdigest(),
              "runner_sha256":hashlib.sha256(pathlib.Path(__file__).read_bytes()).hexdigest(),
              "profile":"v60 Gaussian carrier, no VB, 1000 fit draws + 1000 extraction draws"}
    core=args.core_dir.resolve()
    pin="11a7f5e7f4af780eeabae6c78ed25db489991bac"
    if output(["git","-C",core,"rev-parse","HEAD"])!=pin:
        raise SystemExit("wrong CORE receiving source")
    closure=("include/inlavaan/lisrel_eval_s1.h","include/inlavaan/lisrel_fit_s1.h",
             "src/sem/lisrel_eval_s1.cpp","src/sem/lisrel_fit_s1.cpp","LICENSE.md")
    manifest["core"]=pin;manifest["batches"]=args.batches
    manifest["core_blobs"]={}
    for path in closure:
        expected=output(["git","-C",core,"rev-parse",pin+":"+path])
        actual=output(["git","-C",core,"hash-object",str(core/path)])
        if actual!=expected:raise SystemExit("CORE blob mismatch "+path)
        manifest["core_blobs"][path]=actual
    (root/"provenance.json").write_text(json.dumps(manifest,indent=2)+"\n")
    if run(["Rscript","--vanilla","-e","print(sessionInfo()); print(.libPaths())"],root/"R-session.log"):
        raise SystemExit("R is unavailable; inspect R-session.log")
    work=root/"work";work.mkdir()
    clone=work/"repo"
    if run(["git","clone","--shared","--no-checkout",repo,clone],root/"clone.log"):
        raise SystemExit("isolated source clone failed")
    # No branch updates in the author's checkout. Fetch exact immutable sources.
    if run(["git","-C",clone,"cat-file","-e",OLD+"^{commit}"],root/"old-object.log"):
        if run(["git","-C",clone,"fetch","https://github.com/AlexandreBSimas/INLAvaan.git",OLD],
               root/"old-fetch.log"):
            raise SystemExit("repaired source unavailable")
    if run(["git","-C",clone,"fetch","https://github.com/haziqj/INLAvaan.git",UP],root/"upstream-fetch.log"):
        raise SystemExit("upstream exact source unavailable")
    libs={};builds={}
    for tag,sha in (("rcpp",OLD),("upstream",UP),("current",head)):
        src=work/(tag+"-src");lib=work/(tag+"-lib");lib.mkdir()
        if run(["git","-C",clone,"worktree","add","--detach",src,sha],root/(tag+"-checkout.log")):
            builds[tag]="CHECKOUT_FAIL";continue
        if output(["git","-C",src,"rev-parse","HEAD"])!=sha:
            builds[tag]="IDENTITY_FAIL";continue
        if tag=="current":
            stage=src/"src/shared_lisrel"
            for path in closure:
                dest=(stage/path) if path.startswith("include/") else (stage/"src"/pathlib.Path(path).name)
                if path=="LICENSE.md":dest=stage/"LICENSE.md"
                dest.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(core/path,dest)
                if output(["git","hash-object",dest])!=manifest["core_blobs"][path]:raise SystemExit("staging changed blob")
        rc=run(["R","CMD","INSTALL","--no-multiarch","--library="+str(lib),src],
               root/(tag+"-install.log"),900)
        builds[tag]="PASS" if rc==0 else "INSTALL_FAIL"
        if rc==0: libs[tag]=lib
    (root/"builds.json").write_text(json.dumps(builds,indent=2)+"\n")
    # Run direct regression tests, including new no-meanstructure integration.
    if "current" in libs:
        env["INLAVAAN_RUN_LEGACY_TRANSITION_TESTS"]="true"
        testcmd="library(INLAvaan); testthat::test_file("+json.dumps(str(work/"current-src/tests/testthat/test-legacy-lisrel-transition.R"))+",env=new.env(parent=asNamespace('INLAvaan')),stop_on_failure=TRUE)"
        prior_r_libs=env.get("R_LIBS","")
        env["R_LIBS"]=str(libs["current"])+os.pathsep+prior_r_libs
        test_rc=run(["Rscript","--vanilla","-e",testcmd],root/"transition-tests.log",300)
        env["R_LIBS"]=prior_r_libs
        print("transition regression tests",test_rc,flush=True)
    else:test_rc=1
    routes=(("rcpp","rcpp"),("historical_r","rcpp"),("upstream","upstream"),
            ("current_r","current"),("transition","current"),("shared","current"))
    cohorts=[(c,p) for c in ("fiml","hs","poldem") for p in ("carrier","corrected")]
    cohorts+=[("hs_nomean","carrier"),("multigroup","carrier")]
    statuses=[]
    for case,profile in cohorts:
        d=root/(case+"-"+profile);d.mkdir()
        selected=[v for v in routes if case!="hs_nomean" or v[1]!="rcpp"]
        # Run every arm on the same host with cyclic/reversed order across
        # batches; each batch yields fresh-process cold and warm observations.
        for batch in range(1,args.batches+1):
            order=selected[(batch-1)%len(selected):]+selected[:(batch-1)%len(selected)]
            if batch%2==0:order=list(reversed(order))
            for route,tag in order:
                dest=d/route/f"batch-{batch:02d}";dest.mkdir(parents=True)
                if tag not in libs:status="BUILD_UNAVAILABLE"
                else:
                    cmd=["Rscript","--vanilla",HERE/"worker.R",case,route,args.repetitions,
                         libs[tag],dest,profile,batch]
                    if pathlib.Path("/usr/bin/time").is_file():
                        cmd=["/usr/bin/time","-v","-o",dest/"process-resource.txt"]+cmd
                    rc=run(cmd,dest/"worker.log",400)
                    observed=[(dest/f"rep-{i:02d}"/"status.txt") for i in range(1,args.repetitions+1)]
                    status="PASS" if rc==0 and all(f.is_file() and f.read_text().strip()=="PASS" for f in observed) else "FAIL_OR_PARTIAL"
                statuses.append({"case":case,"profile":profile,"batch":batch,"route":route,"status":status})
                print(case,profile,batch,route,status,flush=True)
    def write_table(path,rows,fields):
        with open(path,"w",newline="") as f:
            w=csv.DictWriter(f,fieldnames=fields,delimiter="\t");w.writeheader();w.writerows(rows)
    write_table(root/"status.tsv",statuses,list(statuses[0]))
    rows=[]
    for f in sorted(root.glob("*/*/batch-*/rep-*/timing.tsv")):
        with open(f,newline="") as fp:rows.extend(csv.DictReader(fp,delimiter="\t"))
    if rows:write_table(root/"all-timings.tsv",rows,list(rows[0]))
    # Raw timings include correctness/probe overhead only in explicit fit
    # route; no speed ratio across different approximation/optimizer policies.
    summary=[]
    for case,profile in cohorts:
        for route,_ in routes:
            rr=[x for x in rows if x["case"]==case and x["profile"]==profile and x["route"]==route and x["phase"]=="warm_fit"]
            if rr:
                summary.append(dict(case=case,profile=profile,route=route,n_warm=len(rr),
                    fit_median=statistics.median(float(x["seconds"]) for x in rr),
                    total_median=statistics.median(float(x["total_seconds"]) for x in rr),
                    stationarity_max=max(float(x["stationarity"]) for x in rr)))
    if summary:write_table(root/"dashboard.tsv",summary,list(summary[0]))
    # Preserve exact evidence digests, no work tree/source build directories.
    manifest_lines=[]
    for f in sorted(root.rglob("*")):
        if f.is_file() and work not in f.parents:
            manifest_lines.append(hashlib.sha256(f.read_bytes()).hexdigest()+"  "+str(f.relative_to(root)))
    (root/"MANIFEST.sha256").write_text("\n".join(manifest_lines)+"\n")
    return int(test_rc!=0 or any(x["status"]!="PASS" for x in statuses))
if __name__=="__main__":sys.exit(main())
