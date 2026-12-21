"""P1.3 stage 2 (development seeds 82-86). No fit, price, or policy changes."""
import argparse
import collections
import fcntl
import json
import os
from pathlib import Path
import re
import shutil
import subprocess as sp
import sys
import time
import traceback

HERE = Path(__file__).resolve().parent
sys.path.append(str(HERE.parent / "stage1"))
from stage1 import (D, DATA, D3, HOME, MD5, N, OLD, PIN, RULES, RUNS, ST, TESTS, TS,
                    call, digest, read, report, require, rowcheck, save, schedule, schedtest)

FIRST = RUNS / "P13S81"
FIRST_MANIFEST = "e05f46cfb739e0cd45083d7d63d6a52569515217fd7e10b2d1924169e8524950"
SEEDS = (82, 83, 84, 85, 86)
NAMES = {f"{a}_{i}_s{s}": f"main_edp_dev_{a}_{i}_n{n}_s{s}"
         for s in SEEDS for a, n in N.items() for i in (0, 1)}
# Mix layouts to keep the 56 slots balanced. Policy streams are keyed by feeder and repetition.
JOBS = {f"{r}{i}_{s}": (r, i, s) for r in RULES for i in range(1, RULES[r]+1) for s in NAMES}


def scheduler_check():
    schedtest()  # also exercises the stop-on-error path in the shared scheduler
    seen = []
    schedule(JOBS, 4, seen.append)
    require(len(seen) == len(set(seen)) == 640 and set(seen) == set(JOBS), "bad coverage")
    require(len(NAMES) == len(set(NAMES.values())) == 80, "case count")
    require(collections.Counter(x.rsplit("_s",1)[1] for x in seen) ==
            {str(seed):128 for seed in SEEDS}, "seeds")
    require(collections.Counter(a[0] for a in JOBS.values()) ==
            {"RAND-H":400, "RAND-F":160, "EXC":80}, "baseline counts")
    report("SCHEDTEST PASSED stage 2: 640 unique jobs, no seed 81 job")


def verify_first():
    manifest = FIRST/"SHA256SUMS"
    require((FIRST/"exit.status").read_text().strip()=="0" and digest(manifest)==FIRST_MANIFEST,
            "stage 1 archive does not match the locally verified copy")
    lines = manifest.read_text().splitlines()
    require(len(lines) == 1178, "stage 1 manifest length")
    for line in lines:
        h, name = line.split(maxsplit=1)
        require(digest(FIRST/name)==h, f"stage 1 drift: {name}")
    report("First stage verified, 1178 files (read only)")


def get_inputs(root):
    verify_first()
    hashes = {str(DATA / name):h for name,h in MD5.items() if "_M_" not in name}
    require(len(hashes)==3, "expected starts, A rows and A final trees")
    # Never read the historical v1 M rows in P1Min.
    mdir = RUNS/"P1M"
    manifest = (mdir/"md5_P1M.txt").read_text().splitlines()
    mday, mend = mdir/"x5_WGT_M_s8286.jsonl", mdir/"end_WGT_M_s8286.json"
    for path in (mday, mend):
        entry, = [x.split()[0] for x in manifest if x.strip() and x.split()[-1] in (path.name, "./"+path.name)]
        hashes[str(path)] = entry
    for path,h in hashes.items():
        require(digest(Path(path),"md5")==h, f"input changed {path}")
    aday, aend = DATA/"x5_WGT_A_s8186.jsonl", DATA/"end_WGT_A_s8186.json"
    rowcheck(root/"M.log",mday,"proposed",PIN,mend,40)
    rowcheck(root/"A.log",aday,"proposed",OLD,aend,48)
    start_by_name={r["feeder"]:r for r in read(ST)}
    plans, ends = {}, {}
    for path,end,ism in [(mday,mend,True),(aday,aend,False)]:
        records=json.loads(end.read_bytes())
        for raw in path.read_bytes().splitlines():
            if not raw.strip():
                continue
            row=json.loads(raw)
            name=row["feeder"]
            if not ism and name.endswith("_s81"):
                continue
            require(name in NAMES.values() and name not in plans and name.split("_")[3].startswith("M")==ism,
                    f"bad case {name}")
            split=row["splits"]["1"]
            st=start_by_name[name]
            require(split["start"]["tree"]==st["splits"]["1"]["start"]["tree"]
                    and row["budget"]==st["budget"], f"start mismatch {name}")
            if ism:
                sw=split["switches"]
                require(sw["world"]["battery_world"]["version"]==2 and sw["cap"]["version"]==2,name)
            plans[name]=raw
            ends[name]=records[name]
    require(set(plans)==set(NAMES.values()),"missing plans")
    with (root/"plan.jsonl").open("xb") as out:
        for name in sorted(plans):
            out.write(plans[name]+b"\n")
    save(root/"prop_end.json",ends)
    for f in ["plan.jsonl","prop_end.json"]:
        hashes[f]=digest(root/f,"md5")
    save(root/"inputs.json",hashes)
    report("Plans verified for 40 A and 40 corrected M cases")


def gates(root):
    scheduler_check()
    call(root/"starts.log",D/"preflight.py","rows",ST,"--step","start","--passive-days",5,
         "--expect",96,"--start-arm","WGT","--commit",OLD,marker="PREFLIGHT PASSED rows")
    get_inputs(root)
    plan=root/"plan.jsonl"
    rowcheck(root/"plan.log",plan,"proposed",None,root/"prop_end.json",80)
    for kind in ("proposed","rand-h","rand-f","exc"):
        for step,source,opt in [("day",ST,["--overrides",D3]),("end",plan,["--arms","WG,WGT"])]:
            call(root/f"{kind}_{step}.log",D/"preflight.py","settings","--step",step,
                 "--passive-days",5,"--seeds",",".join(map(str,SEEDS)),"--kind",kind,"--start-arm","WGT",
                 *opt,"--input",source,"--commit",PIN,
                 marker=f"PREFLIGHT PASSED settings step={step} passive_days=5 penalty=p2 eta_hours=120 world=battery v2 cap v2 kind={kind}")
    report("Inputs and settings passed. Running strict tests.")
    log=call(root/"tests.log","-m","pytest","-q","-p","no:cacheprovider","-rs",
             *[f"ptid/tests/test_{s}.py" for s in TESTS])
    last=log.strip().splitlines()[-1]
    require(re.search(r"\b740 passed\b",last) and not re.search("skipped|failed|error|deselected|xfail|xpass",last),last)
    report("G0 PASSED",last)
    g2days=[FIRST/"jobs"/f"{r}1_{name}_0_s81"/"day.jsonl" for name in ["A2p","M2p"] for r in RULES]
    call(root/"G2.log",HERE/"noise_gate.py","--prop",FIRST/"plan.jsonl","--days",*g2days,marker="G2 PASSED")
    report("G2 PASSED on the registered cases. All new rows also checked at readout.")
    save(root/"gates.json",dict(pin=PIN,inputs=digest(root/"inputs.json"),
                                g2=digest(root/"G2.log"),tests=digest(root/"tests.log")))


def worker(root,key):
    require(not (root/"PAUSE").exists(),"paused")
    job=root/"jobs"/key
    job.mkdir(parents=True)
    rule,rep,short=JOBS[key]
    day,end=job/"day.jsonl",job/"end.json"
    plan=root/"plan.jsonl"
    report("START",key)
    t=time.monotonic()
    try:
        log=call(job/"day.log",D/"day_replay.py",ST,day,1,1,NAMES[short],D3,
                 "--arm","VAL0","--baseline",f"{rule}:{plan}:{rep}",marker="1 days to replay")
        require(not re.search("not replayed|abandoned|missing data|no plan",log),str(job))
        row,=read(day)
        b=row["splits"]["1"]["baseline"]
        require((row["feeder"],b["rule"],b["rep"],b["basis"])==(NAMES[short],rule,rep,"settled"),key)
        rowcheck(job/"day_check.log",day,rule.lower(),PIN)
        call(job/"parts.log",D/"participants_check.py",day,"--expect",1,marker="PARTICIPANTS CHECK PASSED")
        call(job/"dual.log",D/"leader_fixed.py",end,day,"--dual","--arms","D","--loop-arm","WG",
             "--dual-limits","WGT","--certs","--whole-tree","--audit","--workers",1)
        rowcheck(job/"dual_check.log",day,rule.lower(),PIN,end)
        wrong=call(job/"wrong.log",D/"wrong_cert_check.py",day,"--workers",1,marker="0 Algorithm 1 rows, 1 probing rows")
        require(not re.search(r"^\s*skipped: ",wrong,re.M),str(job))
        save(job/"done.json",dict(job=key,day=digest(day),dual=digest(end),commit=PIN,seconds=time.monotonic()-t))
    except Exception:
        (job/"error.log").write_text(traceback.format_exc())
        report("FAILED",key)
        raise
    report("DONE",key)


def final(root):
    verify_first()
    files=[]
    for key in JOBS:
        job=root/"jobs"/key
        mark=json.loads((job/"done.json").read_bytes())
        day=job/"day.jsonl"
        require(mark["job"]==key and mark["commit"]==PIN and mark["day"]==digest(day)
                and mark["dual"]==digest(job/"end.json"),key)
        files.append(day)
    plan=root/"plan.jsonl"
    call(root/"ratio.log",D/"baseline_ratio.py",plan,*files,"--reps","registered",marker="BASELINE CHECK PASSED")
    call(root/"of.log",D/"of_check.py",*files,"--expect",640,"--plan",plan,"--json",root/"of.json",
         marker="OF CHECK PASSED")
    call(root/"audit.log",HERE/"audit2.py",root,marker="AUDIT PASSED: 640")
    call(root/"readout.log",HERE/"readout2.py",root,"--first",FIRST)
    require(all((root/n).stat().st_size>0 for n in ("REPORT.md","REPORT.json","STAGE2.md","STAGE2.json")),
            "missing report")
    with (root/"SHA256SUMS").open("x") as f:
        for p in sorted(root.rglob("*")):
            if p.is_file() and p.name not in ("SHA256SUMS","run.log",".lock","console.log"):
                print(digest(p),"  ",p.relative_to(root),sep="",file=f)
    report("G1 PASSED: 640 new days, 768 pooled. End of approved run.")


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("mode",choices=["schedtest","gates","run","all"])
    p.add_argument("--out",type=Path,default=RUNS/"P13S82to86")
    p.add_argument("--slots",type=int,choices=range(1,57),default=56)
    a=p.parse_args()
    if a.mode=="schedtest":
        return scheduler_check()
    root=a.out.resolve()
    require(root.parent==RUNS.resolve() and re.fullmatch(r"P13S82to86(?:_[0-9]+)?",root.name),"unexpected run path")
    require(sys.flags.optimize==0 and "Topo311" in sys.prefix,"wrong python or assertions off")
    os.chdir(TS)
    os.environ.update(OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1",
                      PYTHONPATH=str(TS),PYTHONIOENCODING="utf-8",PTID_PENALTY="p2",PTID_ETA_HOURS="120",
                      PTID_P0_STRICT="1",PYTHONDONTWRITEBYTECODE="1")
    require(sp.check_output(["git","rev-parse","HEAD"],text=True).strip()==PIN,"wrong research code")
    require(not sp.check_output(["git","status","--porcelain","--untracked-files=no"]),"dirty research code")
    for name in ("data","outputs"):
        require((TS.parent/name).resolve()==(HOME/"Topo"/name).resolve(),"unexpected data link: "+name)
    with (RUNS/".p13s82to86.lock").open("a") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        other=[x for x in RUNS.glob("*13*") if x.is_dir() and x not in (FIRST,root)
               and ((x/"launch.json").exists() or any(x.glob("jobs/*/day.jsonl")) or any(x.glob("x5_*.jsonl")))]
        require(not other,f"check existing P1.3 runs: {other}")
        scripts={x.name:digest(x) for x in HERE.glob("*.py")}
        if a.mode in ("gates","all"):
            root.mkdir()
            save(root/"scripts.json",scripts)
            gates(root)
        if a.mode in ("run","all"):
            require(json.loads((root/"scripts.json").read_bytes())==scripts,"script drift")
            require(json.loads((root/"gates.json").read_bytes())==dict(pin=PIN,inputs=digest(root/"inputs.json"),
                    g2=digest(root/"G2.log"),tests=digest(root/"tests.log")),"G0/G2 changed")
            for path,value in json.loads((root/"inputs.json").read_bytes()).items():
                require(digest(root/path,"md5")==value,"input drift: "+path)
            require(os.cpu_count()>=a.slots and shutil.disk_usage(root).free>5*1024**3,"check cores and disk")
            save(root/"launch.json",dict(pin=PIN,slots=a.slots,jobs=JOBS,first=FIRST_MANIFEST))
            schedule(JOBS,a.slots,lambda key:worker(root,key))
            final(root)


if __name__=="__main__":
    try:
        main()
    except Exception:
        traceback.print_exc()
        report("FAILED. Inspect logs before taking further action.")
        sys.exit(1)
