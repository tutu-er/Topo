#!/usr/bin/env bash
# CLN81 after its two microgrid days were refused by noise_gate.py's version guard (PLAN_CL81.md, "Repair"): continues them from their last
# finished step, waits for all 16 days, then runs the group's own final check. Reads the commands from the plan file.
set -u
IN=$HOME/CLin; ROOT=$HOME/runs/PIPE; G=CLN81
exec "$HOME/miniconda3/envs/Topo311/bin/python" -B - <<'P'
import json, os, subprocess, time
from pathlib import Path
R=Path.home()/"runs/PIPE"; g=json.loads((R/"plan/CLN81.json").read_text()); D=R/"CLN81"
env={**os.environ,"OMP_NUM_THREADS":"1","MKL_NUM_THREADS":"1","OPENBLAS_NUM_THREADS":"1","PYTHONIOENCODING":"utf-8",**g["env"]}
def go(cmd,folder):
    folder.mkdir(exist_ok=True)
    cmd=[c.replace("@DIR",str(folder)).replace("@GROUP",str(D)) for c in cmd]
    return subprocess.Popen(cmd,stdout=open(folder/"job.log","a"),stderr=subprocess.STDOUT,env=env)
live=lambda d: subprocess.run(["pgrep","-f",f"jobs.py day {d} "],capture_output=True).returncode==0
own,tried={}, {}
while True:
    left=[j for j in g["jobs"] if not (D/"jobs"/j["id"]/"done.json").exists()]
    if not left: break
    for j in left:
        d=D/"jobs"/j["id"]
        if j["id"] in own and own[j["id"]].poll() is None: continue
        if not live(d) and not (d/"done.json").exists():
            tried[j["id"]]=tried.get(j["id"],0)+1
            if tried[j["id"]]>1: print("FAILED again",j["id"],flush=True); (D/"FAILED").write_text("cl_resume\n"); raise SystemExit(1)
            print(time.strftime("%FT%TZ",time.gmtime()),"continue",j["id"],flush=True); own[j["id"]]=go(j["cmd"],d)
    time.sleep(15)
rc=go(g["final"],D/"final").wait()
(D/("PASSED" if rc==0 else "FAILED")).write_text(time.strftime("%FT%TZ\n",time.gmtime())); print("final exit",rc,flush=True)
P
