"""Launch P1.3 stage 1 only. Use the unmodified, pinned P1M checkout and a new output directory."""
import argparse
import concurrent.futures as cf
import contextlib
import datetime
import fcntl
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess as sp
import sys
import threading
import time
import traceback

HERE = Path(__file__).resolve().parent
HOME = Path.home()
TS = HOME / "Topo_P1M/topology_study"
DATA = HOME / "P1Min"
RUNS = HOME / "runs"
D = TS / "experiments/node_miqp/diagnostics"
PIN = "fbe496d0fef33a2b5684904307fad48b3c538ddb"
OFC = "90e65e090c3f11abc7c3a21330c907a7d347cff9"
OLD = "a6f837cc0ec5335808efc87e2ed652c96e728444"
D3 = "START_CLIMB=0,SWITCH_CLIMB=0"
MD5 = {
    "starts_WGT_s8186.jsonl": "2a7116552030c20d0f58a2c48290f628",
    "x5_WGT_M_s81.jsonl": "8931789edc2383a2ba9ef7a1c9206d86",
    "end_WGT_M_s81.json": "9e99e1a9884eb2f8419fd7f82ab7dc58",
    "x5_WGT_A_s8186.jsonl": "b8eae301130eee4e3edef95dd60aadd0",
    "end_WGT_A_s8186.json": "5a6c6eeee16b469f57565d2868d924cd",
}
TESTS = """ablation_arms attached_questions battery_world builder_tol case_length edp_wg
half_gap_weights households leader_fixed mg_cases no_crossing_trees of_check of_cleanup
of_offers order_cap p0_baselines p0_dual_short p0_e2_arms p0_integration p0_preflight
passive_tol phase_r power_factor probe_order question_weights random_probing run_safety
w_node_price wgs_select_price wgt xd_simplify_arms xsf_arm""".split()
N = dict(M2p=74, A2p=74, M2s=68, A2s2=68, M1=52, A1=52, M0=55, N0=55)
NAMES = {f"{a}_{i}_s81": f"main_edp_dev_{a}_{i}_n{n}_s81" for a, n in N.items() for i in (0, 1)}
REUSE = {"M2p_1_s81":"OFC", "M1_0_s81":"OFC", "M2p_0_s81":"P1M", "M2s_0_s81":"P1M", "A2p_0_s81":"P1M"}
RULES = {"RAND-H":5, "RAND-F":2, "EXC":1}
JOBS = {f"{r}{i}_{s}": (r,i,s) for s in NAMES for r in RULES for i in range(1,RULES[r]+1)}
REUSED = {key: REUSE[s] for key, (r,i,s) in JOBS.items() if i == 1 and s in REUSE}
ST = DATA / "starts_WGT_s8186.jsonl"
PRINT = threading.Lock()


def report(*args):
    with PRINT:
        print(datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"), *args, flush=True)


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def digest(path, kind="sha256"):
    h = hashlib.new(kind)
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1048576), b""):
            h.update(block)
    return h.hexdigest()


def read(path):
    return [json.loads(line) for line in path.read_bytes().splitlines() if line.strip()]


def save(path, value):
    with path.open("x") as f:
        json.dump(value, f, indent=1)


def call(log, *args, marker=None):
    cmd = [sys.executable, "-B", *map(str,args)]
    env = os.environ.copy()
    if args[0] == "-m" and args[1] == "pytest":
        env.pop("PTID_ETA_HOURS", None)  # same strict suite environment as phaseP1M.sh
    with log.open("x") as out:
        print(sp.list2cmdline(cmd), file=out, flush=True)
        rc = sp.call(cmd, stdout=out, stderr=sp.STDOUT, env=env)
    txt = log.read_text(errors="replace")
    if rc != 0 or (marker and marker not in txt) or "Traceback (most recent call last)" in txt:
        raise RuntimeError(f"{log} exit={rc}, expected {marker!r}\n{txt[-1800:]}")
    return txt


def settings(out, step, kind, source):
    extra = ["--overrides", D3] if step == "day" else ["--arms", "WG,WGT"]
    call(out, D / "preflight.py", "settings", "--step", step, "--passive-days", 5,
         "--seeds", 81, "--kind", kind, "--start-arm", "WGT", *extra, "--input", source,
         "--commit", PIN, marker=f"PREFLIGHT PASSED settings step={step} passive_days=5 penalty=p2 eta_hours=120 world=battery v2 cap v2 kind={kind}")


def rowcheck(out, day, kind, commit, end=None, count=1):
    extra = ["--end",end,"--loop-arm","WG","--dual-limits","WGT"] if end else []
    if commit:
        extra += ["--commit", commit]
    call(out, D / "preflight.py", "rows", day, "--step", "day", "--passive-days", 5,
         "--expect",count,"--kind",kind,"--start-arm","WGT","--day-arm","VAL0",*extra,
         marker="PREFLIGHT PASSED rows")


def schedule(queue, slots, fn):
    """Fail closed. Allow already active subprocesses to finish. Never retry partial output."""
    pending = iter(queue)
    with cf.ThreadPoolExecutor(max_workers=slots) as pool:
        active = set()
        while True:
            while len(active) < slots:
                key = next(pending, None)
                if key is None:
                    break
                active.add(pool.submit(fn,key))
            if not active:
                break
            done, active = cf.wait(active, return_when=cf.FIRST_COMPLETED)
            for task in done:
                task.result()


def schedtest():
    states = []
    lock = threading.Lock()
    live = [0,0]
    def stub(k):
        with lock:
            live[0] += 1
            live[1] = max(live)
            states.append(k)
        time.sleep(.01)
        with lock:
            live[0] -= 1
    schedule(JOBS, 3, stub)
    require(len(JOBS) == len(states) == len(set(states)) == 128 and 1 < live[1] <= 3, "slots/coverage")
    require(len(REUSED) == 15 and all(k.endswith("_s81") for k in JOBS), "scope")
    states.clear()
    def fail(k):
        states.append(k)
        raise RuntimeError("expected")
    with contextlib.suppress(RuntimeError):
        schedule([0,1,2], 1, fail)
    require(states == [0], "scheduler ran past failure")
    report("SCHEDTEST PASSED",len(JOBS),"jobs",len(REUSED),"reused")


def inputs(root):
    hashes = {}
    for n, expected in MD5.items():
        p = DATA / n
        require(digest(p, "md5") == expected, f"input changed: {p}")
        hashes[str(p)] = expected
    plans, ends = {}, {}
    for tag in ["A_s8186","M_s81"]:
        end = json.loads((DATA / f"end_WGT_{tag}.json").read_bytes())
        for line in (DATA / f"x5_WGT_{tag}.jsonl").read_bytes().splitlines():
            if not line.strip():
                continue
            name = json.loads(line)["feeder"]
            if name.endswith("_s81"):
                require(name not in plans, f"duplicate {name}")
                plans[name] = line
                ends[name] = end[name]
    require(set(plans) == set(NAMES.values()), "incorrect plan feeders")
    with (root / "plan.jsonl").open("xb") as out:
        for n in sorted(plans):
            out.write(plans[n] + b"\n")
    save(root / "prop_end.json", ends)
    for key, src in REUSED.items():
        parent = RUNS / src
        path = parent / f"x5_{key}.jsonl"
        manifest = (parent / f"md5_{src}.txt").read_text().splitlines()
        vals = [v.split()[0] for v in manifest if v.strip() and Path(v.split()[-1]).name == path.name]
        require(vals == [digest(path, "md5")], f"MD5 mismatch or entry missing: {path}")
        hashes[str(path)] = vals[0]
        (root / "jobs" / key).mkdir(parents=True)
        p = root / "jobs" / key / "day.jsonl"
        shutil.copyfile(path,p)
        require(digest(p,"md5")==vals[0], "copy mismatch")
    hashes["plan.jsonl"] = digest(root/"plan.jsonl","md5")
    save(root / "inputs.json", hashes)
    report("Verified inputs",len(hashes),"including",len(REUSED),"old days")


def gates(root):
    schedtest()
    inputs(root)
    call(root/"starts.log",D/"preflight.py","rows",ST,"--step","start","--passive-days",5,
         "--expect",96,"--start-arm","WGT","--commit",OLD,marker="PREFLIGHT PASSED rows")
    plan = root/"plan.jsonl"
    rowcheck(root/"plan.log",plan,"proposed",None,root/"prop_end.json",16)
    for kind in ("proposed","rand-h","rand-f","exc"):
        settings(root/f"settings_{kind}.log","day",kind,ST)
        settings(root/f"settings_end_{kind}.log","end",kind,plan)
    for key, src in REUSED.items():
        job=root/"jobs"/key
        rowcheck(job/"reuse.log",job/"day.jsonl",JOBS[key][0].lower(),OFC if src=="OFC" else PIN)
    call(root/"reused.log",HERE/"audit_days.py",root,"--reused",marker="AUDIT PASSED")
    report("Inputs and settings passed. Running strict tests.")
    log = call(root/"tests.log","-m","pytest","-q","-p","no:cacheprovider","-rs",
               *[f"ptid/tests/test_{s}.py" for s in TESTS])
    last = log.strip().splitlines()[-1]
    require(re.search(r"\b740 passed\b",last) and not re.search("skipped|failed|error|deselected|xfail|xpass",last),last)
    report("G0 PASSED",last)
    days = [root/"jobs"/key/"day.jsonl" for key in REUSED if JOBS[key][2] in ("A2p_0_s81","M2p_0_s81")]
    require(len(days)==6, "G2 inputs")
    call(root/"G2.log",HERE/"noise_gate.py","--prop",plan,"--days",*days,marker="G2 PASSED")
    report("G2 PASSED")
    save(root/"gates.json", {"pin":PIN,"plan":digest(plan),"inputs":digest(root/"inputs.json"),
                             "g2":digest(root/"G2.log"),"tests":digest(root/"tests.log")})


def worker(root,key):
    job = root/"jobs"/key
    job.mkdir(exist_ok=key in REUSED)
    rule,rep,short = JOBS[key]
    day, end = job/"day.jsonl", job/"end.json"
    plan = root/"plan.jsonl"
    code = OFC if REUSED.get(key) == "OFC" else PIN
    require(not (root / "PAUSE").exists(), "queue paused")
    report("START",key,"reuse" if key in REUSED else "new")
    if key not in REUSED:
        log = call(job/"day.log",D/"day_replay.py",ST,day,1,1,NAMES[short],D3,
                   "--arm","VAL0","--baseline",f"{rule}:{plan}:{rep}",marker="1 days to replay")
        require(not re.search("not replayed|abandoned|missing data|no plan",log),str(job))
    row, = read(day)
    b = row["splits"]["1"]["baseline"]
    require((row["feeder"], b["rule"], b["rep"], b["basis"]) == (NAMES[short],rule,rep,"settled"),str(key))
    rowcheck(job/"day_check.log",day,rule.lower(),code)
    call(job/"parts.log",D/"participants_check.py",day,"--expect",1,marker="PARTICIPANTS CHECK PASSED")
    call(job/"dual.log",D/"leader_fixed.py",end,day,"--dual","--arms","D","--loop-arm","WG",
         "--dual-limits","WGT","--certs","--whole-tree","--audit","--workers",1)
    rowcheck(job/"dual_check.log",day,rule.lower(),code,end)
    wrong = call(job/"wrong.log", D/"wrong_cert_check.py",day,"--workers",1,marker="0 Algorithm 1 rows, 1 probing rows")
    require(not re.search(r"^\s*skipped: ",wrong,re.M),str(job))
    save(job/"done.json", {"job":key,"day":digest(day),"dual":digest(end),"commit":code})
    report("DONE",key)


def final(root):
    files = []
    for key in JOBS:
        job = root/"jobs"/key
        mark = json.loads((job/"done.json").read_bytes())
        day = job/"day.jsonl"
        require(mark["job"]==key and mark["day"]==digest(day) and mark["dual"]==digest(job/"end.json"),key)
        files.append(day)
    plan = root/"plan.jsonl"
    call(root/"ratio.log",D/"baseline_ratio.py",plan,*files,"--reps","registered",marker="BASELINE CHECK PASSED")
    call(root/"of.log",D/"of_check.py",*files,"--expect",128,"--plan",plan,"--json",root/"of.json",
         marker="OF CHECK PASSED")
    call(root/"audit.log",HERE/"audit_days.py",root,"--of-json",root/"of.json",marker="AUDIT PASSED")
    call(root/"readout.log",HERE/"readout.py",root)
    require(all((root/n).stat().st_size>0 for n in ("REPORT.md","REPORT.json")), "missing report")
    with (root/"SHA256SUMS").open("x") as f:
        for p in sorted(root.rglob("*")):
            if p.is_file() and p.name not in ("SHA256SUMS","run.log",".lock","console.log"):
                print(digest(p), " ", p.relative_to(root),sep="",file=f)
    report("G1 PASSED: 128 seed-81 days. No further stage.")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("mode", choices=["schedtest","gates","run","all"])
    p.add_argument("--out",type=Path,default=RUNS/"P13S81")
    p.add_argument("--slots",type=int,choices=range(1,57),default=56)
    a=p.parse_args()
    if a.mode=="schedtest":
        return schedtest()
    root = a.out.resolve()
    require(root.parent==RUNS.resolve() and re.fullmatch(r"P13S81(?:_[0-9]+)?",root.name),"unexpected run path")
    require(sys.flags.optimize==0 and "Topo311" in sys.prefix, "wrong python or assertions off")
    os.chdir(TS)
    os.environ.update(OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1",
                      PYTHONPATH=str(TS),PYTHONIOENCODING="utf-8",PTID_PENALTY="p2",PTID_ETA_HOURS="120",
                      PTID_P0_STRICT="1",PYTHONDONTWRITEBYTECODE="1")
    require(sp.check_output(["git","rev-parse","HEAD"],text=True).strip()==PIN, "wrong research code")
    require(not sp.check_output(["git","status","--porcelain","--untracked-files=no"]), "dirty research code")
    for name in ("data","outputs"):
        require((TS.parent/name).resolve()==(HOME/"Topo"/name).resolve(), "unexpected data link: "+name)
    with (RUNS/".p13s81.lock").open("a") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX | fcntl.LOCK_NB)
        if a.mode in ("gates","all"):
            root.mkdir()
            save(root/"scripts.json",{x.name:digest(x) for x in HERE.glob("*.py")})
            gates(root)
        if a.mode in ("run","all"):
            require(json.loads((root/"scripts.json").read_bytes())=={x.name:digest(x) for x in HERE.glob("*.py")},
                    "script changed after gates")
            manifest=json.loads((root/"gates.json").read_bytes())
            require(manifest=={"pin":PIN,"plan":digest(root/"plan.jsonl"),"inputs":digest(root/"inputs.json"),
                               "g2":digest(root/"G2.log"),"tests":digest(root/"tests.log")}, "G0/G2 changed")
            for path, value in json.loads((root/"inputs.json").read_bytes()).items():
                require(digest(root/path,"md5")==value,"input drift: "+path)
            for key, src in REUSED.items():
                require(digest(root/"jobs"/key/"day.jsonl")==digest(RUNS/src/f"x5_{key}.jsonl"),key)
            other = [x for x in RUNS.glob("*13*") if x.is_dir() and x!=root and
                     (any(x.glob("jobs/*/done.json")) or any(x.glob("x5_*.jsonl")))]
            require(not other,f"check existing P1.3 runs: {other}")
            require(os.cpu_count() >= a.slots, "not enough cpus")
            require(shutil.disk_usage(root).free > 5*1024**3,"insufficient disk")
            save(root/"launch.json",dict(pin=PIN,slots=a.slots,jobs=JOBS,reuse=REUSED))
            schedule(JOBS,a.slots,lambda key:worker(root,key))
            final(root)


if __name__=="__main__":
    try:
        main()
    except Exception:
        traceback.print_exc()
        report("FAILED. Inspect logs before taking further action.")
        sys.exit(1)
