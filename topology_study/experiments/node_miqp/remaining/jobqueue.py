"""The job queue of the remaining development experiments on the server (PLAN_REMAINING.md). Standard library only.

  python jobqueue.py ROOT            run until nothing is left (one instance per ROOT)
  python jobqueue.py ROOT --status   print the state
  python jobqueue.py --simulate CORES GB PLAN.json ...    the same launch rule on the plans' estimated hours and memory

ROOT/plan/*.json    the groups; a new file may be dropped in at any time (write it elsewhere, then move it in):
  {"group", "priority" (lower first), "after": [groups that must have passed], "env": {}, "final": [command] or null,
   "jobs": [{"id", "cmd": [...], "needs": [job ids of this group or "group/id"], "hours", "gb"}]}
  In a command, @DIR is the job's folder and @GROUP the group's.
ROOT/<group>/jobs/<id>/   the job's folder: job.log, its outputs, done.json (written by the job, last)
ROOT/<group>/PASSED       written after every job is done and the final command has succeeded; FAILED if it has not
ROOT/events.log           what happened; ROOT/status.json the state, every pass
ROOT/PAUSE, ROOT/<group>/PAUSE   no new job (of the group) starts while the file is there; ROOT/KEEP (a UTC epoch): do not end
                          before that time although nothing is left

Which job starts: groups by priority, in a group the job with the longest chain behind it first. A job that does not fit is
passed over and a later one that fits starts, so a lower group fills what a higher one cannot use.
Room: one job per core, at most CORES busy cores with those of other programs, and memory: what is free now, less what the
running jobs may still take (their estimate in the first 15 minutes, when the data are built; GROW later), less RESERVE, must hold the job's estimate.
Failure: exit 3 means that data or settings are wrong; the group starts nothing more, and what depends on it waits. Any other
failure (killed, out of memory, licence, disk) is repeated up to twice; the job continues after its last finished step.
Five such failures within an hour pause the whole queue. Below FLOOR of free memory the newest job of this queue is
stopped and goes back to the queue: never another program's."""

import json
import os
import signal
import subprocess
import sys
import time
from pathlib import Path

CORES, RESERVE, FLOOR, TICK, REPEATS, BRAKE = 58, 12., 5., 15., 2, 5
GROW = .3                      # GB: what a process past its first BUILD seconds, or of another program, may still take
BUILD = 900.


def utc(t=None):
    return time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime(t))


def load(paths):
    """The groups' jobs: {"group/id": job} with its group, needs in full and the hours of the longest chain from it."""
    J, G = {}, {}
    for p in paths:
        g = json.loads(Path(p).read_text())
        assert g["group"] not in G, f"group {g['group']} twice"
        G[g["group"]] = dict(g, file=str(p))
        for j in g["jobs"]:
            k = f"{g['group']}/{j['id']}"
            assert k not in J, f"{k} twice"
            J[k] = dict(j, key=k, group=g["group"], needs=[n if "/" in n else f"{g['group']}/{n}" for n in j.get("needs", [])])
    for k, j in J.items():
        j["chain"] = None

    def chain(k):
        j = J[k]
        if j["chain"] is None:
            j["chain"] = j["hours"]+max((chain(n) for n in after[k]), default=0.)
        return j["chain"]
    after = {k: [] for k in J}
    for k, j in J.items():
        for n in j["needs"]:
            if n in J:
                after[n].append(k)
    for k in J:
        chain(k)
    return J, G


def pick(J, G, state, passed, held, room):
    """The first job that may start and fits, or None. state: {key: "done" | "live" | "failed" | missing}."""
    best = None
    for k, j in J.items():
        g = G[j["group"]]
        if k in state or j["group"] in held or not all(x in passed for x in g.get("after", [])):
            continue
        if not all(state.get(n) == "done" for n in j["needs"]) or j["gb"] > room:
            continue
        rank = (g["priority"], -j["chain"], k)
        if best is None or rank < best[0]:
            best = (rank, j)
    return best and best[1]


# ------------------------------------------------------------------ the machine
def processes():
    """{pid: (parent, cpu seconds, resident GB, name)}"""
    out, tick, page = {}, os.sysconf("SC_CLK_TCK"), os.sysconf("SC_PAGE_SIZE")
    for p in Path("/proc").iterdir():
        if p.name.isdigit():
            try:
                a, b = (p/"stat").read_text().rsplit(")", 1)
                f = b.split()
                out[int(p.name)] = (int(f[1]), (int(f[11])+int(f[12]))/tick, int(f[21])*page/1e9, a.split("(", 1)[1])
            except (OSError, IndexError, ValueError):
                pass
    return out


def tree(pid, P):
    kids = {}
    for q, (parent, *_) in P.items():
        kids.setdefault(parent, []).append(q)
    out, todo = set(), [pid]
    while todo:
        q = todo.pop()
        if q in P and q not in out:
            out.add(q)
            todo += kids.get(q, [])
    return out


def free_gb():
    for line in open("/proc/meminfo"):
        if line.startswith("MemAvailable"):
            return int(line.split()[1])*1024/1e9


class Queue:
    def __init__(self, root):
        self.root = Path(root).resolve()
        self.state, self.live, self.tries, self.trouble, self.finals = {}, {}, {}, [], {}
        self.J, self.G, self.seen, self.cpu, self.t, self.first = {}, {}, set(), {}, time.time(), True
        self.passed, self.held, self.orphans = set(), set(), None

    def say(self, *x):
        line = " ".join([utc(), *map(str, x)])
        print(line, flush=True)
        with open(self.root/"events.log", "a") as f:
            f.write(line+"\n")

    def read(self):
        files = sorted((self.root/"plan").glob("*.json"))
        if {str(f) for f in files} == self.seen:
            return
        try:
            self.J, self.G = load(files)
        except Exception as e:                    # a bad new file must not end what runs: the old plan stays
            self.say("BAD PLAN FILE", repr(e))
            self.seen = {str(f) for f in files}
            return
        for f in files:
            if str(f) not in self.seen:
                g = next(g for g in self.G.values() if g["file"] == str(f))
                self.say("GROUP", g["group"], f"{len(g['jobs'])} jobs, {sum(j['hours'] for j in g['jobs']):.0f} job-h")
        self.seen = {str(f) for f in files}
        for k, j in self.J.items():
            if k not in self.state and (self.dir(j)/"done.json").exists():
                self.state[k] = "done"
        for g in self.G:
            if (self.root/g/"PASSED").exists():
                self.passed.add(g)
            elif (self.root/g/"FAILED").exists():
                self.held.add(g)
        if self.orphans is None:                  # jobs of an earlier queue that still run: wait for them, never twice
            self.orphans = {}
            for p in Path("/proc").iterdir():
                if p.name.isdigit():
                    try:
                        words = (p/"cmdline").read_bytes().decode(errors="replace").split("\0")
                    except OSError:
                        continue
                    for k, j in self.J.items():
                        if self.state.get(k) != "done" and str(self.dir(j)) in words:
                            self.orphans[k], self.state[k] = int(p.name), "live"
            if self.orphans:
                self.say("FOUND RUNNING", *sorted(self.orphans))

    def dir(self, j):
        return self.root/j["group"]/"jobs"/j["id"]

    def launch(self, key, cmd, folder, group, gb):
        folder.mkdir(parents=True, exist_ok=True)
        env = {**os.environ, "OMP_NUM_THREADS": "1", "MKL_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1",
               "PYTHONIOENCODING": "utf-8", **self.G[group].get("env", {})}
        cmd = [str(c).replace("@DIR", str(folder)).replace("@GROUP", str(self.root/group)) for c in cmd]
        log = open(folder/"job.log", "a")
        log.write(f"--- {utc()} {' '.join(cmd)}\n")
        log.flush()
        p = subprocess.Popen(cmd, stdout=log, stderr=subprocess.STDOUT, env=env, start_new_session=True)
        log.close()
        self.live[key] = dict(p=p, t=time.time(), gb=gb, group=group, folder=folder, stopped=False)

    def reap(self):
        for k, pid in list((self.orphans or {}).items()):
            if not Path(f"/proc/{pid}").exists():
                del self.orphans[k]
                self.state.pop(k)
                if (self.dir(self.J[k])/"done.json").exists():
                    self.state[k] = "done"
        for k, x in list(self.live.items()):
            rc = x["p"].poll()
            if rc is None:
                continue
            del self.live[k]
            hours = (time.time()-x["t"])/3600
            if k.endswith("/FINAL"):
                g = x["group"]
                (self.root/g/("PASSED" if rc == 0 else "FAILED")).write_text(utc()+"\n")
                self.passed.add(g) if rc == 0 else self.held.add(g)
                self.say("GROUP PASSED" if rc == 0 else "GROUP CHECK FAILED", g)
            elif rc == 0 and (x["folder"]/"done.json").exists():
                self.state[k] = "done"
                with open(self.root/"times.log", "a") as f:
                    f.write(f"{utc()} {k} {hours:.3f} h {x.get('peak', 0):.1f} GB\n")
            elif x["stopped"]:                    # stopped for memory: back to the queue, not counted
                self.state.pop(k, None)
            elif rc == 3:
                self.state[k] = "failed"
                self.held.add(x["group"])
                self.say("JOB WRONG", k, "its group starts nothing more; see", x["folder"]/"job.log")
            else:
                self.tries[k] = self.tries.get(k, 0)+1
                self.trouble.append(time.time())
                if self.tries[k] > REPEATS:
                    self.state[k] = "failed"
                    self.held.add(x["group"])
                    self.say("JOB FAILED", k, f"exit {rc}, {self.tries[k]} times; its group starts nothing more")
                else:
                    self.state.pop(k, None)
                    self.say("REPEAT", k, f"exit {rc} after {hours:.2f} h")
                if len([t for t in self.trouble if t > time.time()-3600]) >= BRAKE:
                    (self.root/"PAUSE").write_text(f"{BRAKE} failures within an hour\n")
                    self.say(f"QUEUE PAUSED: {BRAKE} failures within an hour")

    def room(self):
        """(free cores, GB a new job may take)"""
        P, now = processes(), time.time()
        mine = {k: tree(x["p"].pid, P) for k, x in self.live.items()}
        own = set().union(*mine.values()) if mine else set()
        dt = max(now-self.t, 1.)
        others = sum(1 for q, (_, c, _, _) in P.items() if q not in own and q in self.cpu and (c-self.cpu[q])/dt > .5)
        self.cpu, self.t = {q: v[1] for q, v in P.items()}, now
        grow = 0.
        for k, x in self.live.items():
            used = sum(P[q][2] for q in mine[k])
            x["peak"] = max(x.get("peak", 0.), used)
            grow += max(0., x["gb"]-used) if now-x["t"] < BUILD else GROW
        free = free_gb()
        if self.first:                            # the first pass only learns what the other programs use
            self.first, others = False, CORES
        self.now = dict(others=others, free=round(free, 1), grow=round(grow, 1))
        return CORES-others-len(self.live), free-grow-GROW*others-RESERVE, free

    def step(self):
        self.read()
        self.reap()
        cores, gb, free = self.room()
        if free < FLOOR and any(not x["stopped"] for x in self.live.values()):
            k = max((k for k, x in self.live.items() if not x["stopped"]), key=lambda k: self.live[k]["t"])
            self.live[k]["stopped"] = True
            os.killpg(self.live[k]["p"].pid, signal.SIGKILL)
            self.say("LOW MEMORY", f"{free:.1f} GB: stopped the newest job {k}; it goes back to the queue")
            return
        for g, x in self.G.items():
            if g in self.passed or g in self.held or f"{g}/FINAL" in self.live:
                continue
            if all(self.state.get(f"{g}/{j['id']}") == "done" for j in x["jobs"]):
                if x.get("final"):
                    self.launch(f"{g}/FINAL", x["final"], self.root/g/"final", g, 2.)
                else:
                    (self.root/g/"PASSED").write_text(utc()+"\n")
                    self.passed.add(g)
                    self.say("GROUP PASSED", g)
        if not (self.root/"PAUSE").exists():
            held = self.held | {g for g in self.G if (self.root/g/"PAUSE").exists()}
            n = 0
            while cores > 0 and n < 8:            # at most 8 a pass: their memory shows only when they have begun
                j = pick(self.J, self.G, self.state, self.passed, held, gb)
                if j is None:
                    break
                self.launch(j["key"], j["cmd"], self.dir(j), j["group"], j["gb"])
                self.state[j["key"]] = "live"
                cores, gb, n = cores-1, gb-j["gb"], n+1
        self.write()

    def write(self):
        count = {}
        for k, j in self.J.items():
            c = count.setdefault(j["group"], dict(done=0, live=0, failed=0, waiting=0, hours_left=0.))
            s = self.state.get(k, "waiting")
            c[s] += 1
            c["hours_left"] = round(c["hours_left"]+(j["hours"] if s in ("waiting", "live") else 0.), 1)
        out = dict(time=utc(), pid=os.getpid(), live=len(self.live), **self.now, groups=count, passed=sorted(self.passed),
                   held=sorted(self.held), paused=(self.root/"PAUSE").exists())
        t = self.root/"status.json.part"
        t.write_text(json.dumps(out, indent=1))
        os.replace(t, self.root/"status.json")

    def left(self):
        """Whether anything runs or may still start."""
        if self.live or self.orphans or self.first:
            return True
        keep = self.root/"KEEP"
        if keep.exists() and time.time() < float(keep.read_text()):
            return True
        if (self.root/"PAUSE").exists():
            return False
        return pick(self.J, self.G, self.state, self.passed, self.held | {g for g in self.G if (self.root/g/"PAUSE").exists()},
                    1e9) is not None or any(g not in self.passed | self.held and
                    all(self.state.get(f"{g}/{j['id']}") == "done" for j in x["jobs"]) for g, x in self.G.items())

    def run(self):
        self.say("QUEUE STARTED", f"pid {os.getpid()}, {CORES} cores, {RESERVE} GB kept free")
        self.step()
        while self.left():
            time.sleep(TICK)
            self.step()
        wait = {g: c for g, c in json.loads((self.root/"status.json").read_text())["groups"].items() if g not in self.passed}
        self.say("QUEUE ENDED", f"{len(self.passed)} groups passed; not passed: {json.dumps(wait) if wait else 'none'}")


def simulate(cores, gb, paths):
    """The launch rule on the estimates: {group: (first start, end)} in hours, job-hours, cores used over time."""
    import heapq
    J, G = load(paths)
    state, passed, now, live, span, used = {}, set(), 0., [], {}, 0.
    room = gb-RESERVE
    while True:
        while len(live) < cores and (j := pick(J, G, state, passed, set(), room)):
            heapq.heappush(live, (now+j["hours"], j["key"]))
            state[j["key"]], room = "live", room-j["gb"]
            span.setdefault(j["group"], [now, now])
        if not live:
            break
        t, k = heapq.heappop(live)
        used += (t-now)*(len(live)+1)
        now, state[k], room = t, "done", room+J[k]["gb"]
        g = J[k]["group"]
        span[g][1] = now
        if all(state.get(f"{g}/{x['id']}") == "done" for x in G[g]["jobs"]):
            passed.add(g)
    assert all(s == "done" for s in state.values()) and len(state) == len(J), "jobs that can never start"
    return span, sum(j["hours"] for j in J.values()), now, used/(cores*now)


def main(argv):
    if argv[0] == "--simulate":
        span, hours, end, share = simulate(int(argv[1]), float(argv[2]), argv[3:])
        for g, (a, b) in sorted(span.items(), key=lambda x: x[1]):
            print(f"{g:14s} {a:5.1f} to {b:5.1f} h")
        print(f"{hours:.0f} job-h, {end:.1f} h, {100*share:.0f}% of {argv[1]} cores")
        return 0
    root = Path(argv[0])
    if "--status" in argv:
        print((root/"status.json").read_text())
        return 0
    (root/"plan").mkdir(parents=True, exist_ok=True)
    import fcntl                                   # Linux only; --simulate runs anywhere
    lock = open(root/"lock", "w")
    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    Queue(root).run()
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
