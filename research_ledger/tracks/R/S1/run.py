#!/usr/bin/env python3
"""Bounded fresh public-data benchmark. No sealed runners or private inputs."""
import argparse,csv,json,os,pathlib,platform,statistics,subprocess,sys,time,hashlib
OLD="0cb709fd1e7afb8fa07e9977718beadd6d87a3ed"
UP="a3fd8ffa1c8d72ef53dafc58f5c711f840db072f"
HERE=pathlib.Path(__file__).resolve().parent
def main():
    p=argparse.ArgumentParser()
    p.add_argument("--repo",required=True,type=pathlib.Path)
    p.add_argument("--out",required=True,type=pathlib.Path)
    p.add_argument("--deps",type=pathlib.Path)
    p.add_argument("--repetitions",type=int,default=2,choices=range(2,6))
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
        rc=run(["R","CMD","INSTALL","--no-multiarch","--library="+str(lib),src],
               root/(tag+"-install.log"),900)
        builds[tag]="PASS" if rc==0 else "INSTALL_FAIL"
        if rc==0: libs[tag]=lib
    (root/"builds.json").write_text(json.dumps(builds,indent=2)+"\n")
    cases=("hs","multigroup","gcp","fiml","poldem")
    routes=(("rcpp","rcpp"),("historical_r","rcpp"),("upstream","upstream"),
            ("current_r","current"),("transition","current"))
    statuses=[]
    for case in cases:
        d=root/case;d.mkdir()
        for route,tag in routes:
            dest=d/route;dest.mkdir()
            if case=="gcp" and tag!="rcpp":
                status="INCOMPATIBLE_GCP"
            elif tag not in libs:
                status="BUILD_UNAVAILABLE"
            else:
                rc=run(["Rscript","--vanilla",HERE/"worker.R",case,route,args.repetitions,
                        libs[tag],dest],dest/"worker.log",300)
                observed=[(dest/f"rep-{i:02d}"/"status.txt") for i in range(1,args.repetitions+1)]
                status=("PASS" if rc==0 and all(f.is_file() and f.read_text().strip()=="PASS"
                                                  for f in observed)
                        else "FAIL_OR_PARTIAL")
            statuses.append({"case":case,"route":route,"status":status})
            print(case,route,status,flush=True)
    def write_table(path,rows,fields):
        with open(path,"w",newline="") as f:
            w=csv.DictWriter(f,fieldnames=fields,delimiter="\t");w.writeheader();w.writerows(rows)
    write_table(root/"status.tsv",statuses,["case","route","status"])
    rows=[]
    for f in sorted(root.glob("*/*/rep-*/timing.tsv")):
        with open(f,newline="") as fp: rows.extend(csv.DictReader(fp,delimiter="\t"))
    if rows: write_table(root/"all-timings.tsv",rows,list(rows[0]))
    def probe_values(path):
        with open(path,newline="") as f:
            rr=list(csv.reader(f,delimiter="\t"))
        return rr[0],[[float(x) for x in row] for row in rr[1:]]
    comparisons=[]
    for case in cases:
        for route,_ in routes:
            rr=[x for x in rows if x["case"]==case and x["route"]==route]
            warm=[float(x["seconds"]) for x in rr if x["phase"]=="warm_fit"]
            cold=[float(x["seconds"]) for x in rr if x["phase"]=="cold_fit"]
            med=statistics.median(warm) if warm else None
            comp={"case":case,"route":route,"n_warm":len(warm),"cold_seconds":cold[0] if cold else "",
                  "warm_median":med if med is not None else "",
                  "warm_min":min(warm) if warm else "","warm_max":max(warm) if warm else "",
                  "warm_total_median":statistics.median(float(x["total_seconds"]) for x in rr
                     if x["phase"]=="warm_fit") if warm else "",
                  "target_vs_rcpp":"NOT_CHECKED","max_value_gap":"","max_score_gap":"",
                  "rcpp_over_route":"", "upstream_over_route":""}
            a=root/case/"rcpp"/"rep-01"/"probes.tsv";b=root/case/route/"rep-01"/"probes.tsv"
            if a.is_file() and b.is_file():
                ka,va=probe_values(a);kb,vb=probe_values(b)
                if ka==kb and len(va)==len(vb) and all(len(x)==len(y) for x,y in zip(va,vb)):
                    dv=max(abs(x[0]-y[0])/max(1,abs(x[0])) for x,y in zip(va,vb))
                    dg=max(abs(u-v)/max(1,abs(u)) for x,y in zip(va,vb) for u,v in zip(x[1:],y[1:]))
                    comp.update(max_value_gap=dv,max_score_gap=dg,
                                target_vs_rcpp="THREE_PROBES_PASS" if dv<=1e-9 and dg<=1e-6 else "REVIEW")
            comparisons.append(comp)
    status_map={(x["case"],x["route"]):x["status"] for x in statuses}
    for row in comparisons:
        def comparable(x):
            return (x["target_vs_rcpp"]=="THREE_PROBES_PASS"
                    and status_map[(x["case"],x["route"])]=="PASS"
                    and x["warm_median"] not in ("",0))
        if not comparable(row):continue
        for ref,field in (("rcpp","rcpp_over_route"),("upstream","upstream_over_route")):
            b=next(x for x in comparisons if x["case"]==row["case"] and x["route"]==ref)
            if comparable(b):
                row[field]=b["warm_median"]/row["warm_median"]
    write_table(root/"dashboard.tsv",comparisons,list(comparisons[0]))
    # Package source/build directories are NOT evidence payload; only logs and result files.
    if any(x["status"] not in ("PASS","INCOMPATIBLE_GCP") for x in statuses):
        return 1
    return 0
if __name__=="__main__":sys.exit(main())
