#!/usr/bin/env python3
"""Serial benchmark controller; never runs the sealed reference jobs."""
import csv, json, os, pathlib, subprocess, sys
root=pathlib.Path(sys.argv[1]).resolve()
worker=pathlib.Path(__file__).with_name("worker.R").resolve()
out=root/"receipts"; out.mkdir(exist_ok=True)
env=dict(os.environ)
for k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","BLIS_NUM_THREADS","VECLIB_MAXIMUM_THREADS","NUMEXPR_NUM_THREADS"): env[k]="1"
# First slice: HS and PDEM in both approximation profiles; then FIML/multigroup/GCP carrier.
cases=[("hs","carrier"),("hs","corrected"),("poldem","carrier"),("poldem","corrected"),("fiml","carrier"),("multigroup","carrier"),("gcp","carrier")]
if os.environ.get("S0_SMOKE")=="1": cases=cases[:1]
rows=[]
for i,(case,profile) in enumerate(cases):
    for route in (("A","B","C") if i%2==0 else ("C","B","A")):
        d=out/f"{case}-{profile}-{route}";d.mkdir(exist_ok=False)
        lib=root/("lib-A" if route=="A" else "lib-B")
        cmd=["/usr/bin/time","-v","-o",str(d/"process-resource.txt"),"timeout","--kill-after=10s","180s","Rscript","--vanilla",str(worker),route,case,profile,str(lib),str(d)]
        (d/"command.json").write_text(json.dumps(cmd)+"\n")
        with (d/"stdout.log").open("w") as a,(d/"stderr.log").open("w") as b:
            rc=subprocess.run(cmd,env=env,stdout=a,stderr=b).returncode
        rec={"route":route,"case":case,"profile":profile,"process_exit":rc,"result_files":len(list(d.glob("result-*.tsv")))}
        rows.append(rec); print(rec,flush=True)
        (out/"process-status.json").write_text(json.dumps(rows,indent=2)+"\n")
        files=sorted(out.glob("*/result-*.tsv"))
        if files:
            with (out/"results.tsv").open("w") as f:
                f.write(files[0].read_text().splitlines()[0]+"\n")
                for x in files: f.write("\n".join(x.read_text().splitlines()[1:])+"\n")
