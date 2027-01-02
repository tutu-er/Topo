"""Faults of the 4 + 1 window, made on purpose: window.py must report each.

    PTID_ETA_HOURS=96 python -B test_window.py JOBS SHORT [logs|code]        JOBS: the folder of the 4 + 1 jobs at V = 20,000; SHORT: M1_0_s81. Needs the code of the runs, as window.py does; about two minutes, nothing is solved.
The second value's group is made here from the first one's days (EXC and PROP under the name and value of V = 5,000, and, as in the runs, without a start of its own)."""
import json
import shutil
import sys
import tempfile
from pathlib import Path
from unittest.mock import patch

import window as W


def say(name, bad, word):
    ok = not bad if word is None else any(word in x for x in bad)
    print("ok" if ok else "NOT FOUND", name, "->", bad[:2])
    return ok


def in_logs(J, short):
    """Faults of the record: each in a copy of the case's finished jobs."""
    def day(f):
        def change(D):
            r = W.row(D/"day.jsonl")
            f(r["splits"]["1"])
            (D/"day.jsonl").write_text(json.dumps(r), encoding="utf-8")
        return change

    def end(D):
        e = json.loads((D/"end.json").read_text(encoding="utf-8"))
        next(iter(e.values()))["penalty"]["eta"] *= 1.001
        (D/"end.json").write_text(json.dumps(e), encoding="utf-8")
    first = lambda s: s["days"][0]["hourly"][0]["delivery"]
    faults = (("no fault", None, None), ("eta of 120 hours in the day", day(lambda s: s["penalty"].update(eta_hours=120)), "penalty"), ("another eta in the day", day(lambda s: s["penalty"].update(eta=s["penalty"]["eta"]*1.001)), "penalty"),
              ("another eta at the day's end", end, "penalty"), ("a start on 120 hours", day(lambda s: s["start"].update(hours=120)), "hours or start"), ("another start tree", day(lambda s: s["start"]["tree"].pop()), "hours or start"),
              ("another charge at hour 0", day(lambda s: first(s)["soc"].update({k: v+.1 for k, v in list(first(s)["soc"].items())[:1]})), "charges or offers"),
              ("other offers at hour 0", day(lambda s: first(s)["offered_up"].update({k: v+.1 for k, v in list(first(s)["offered_up"].items())[:1]})), "charges or offers"))
    world = lambda D: (D/"world.json").write_text((D/"world.json").read_text().replace('"sha256": "', '"sha256": "0'))
    faults += (("another record of the start's search", day(lambda s: s["start"].update(seconds_of=1)), "another start"), ("other switches of the start", day(lambda s: s["start_switches"].update(p_s=1)), "another start"),
               ("other data or noise", world, "other data or noise"), ("another value than its name", lambda D: D.rename(D.parent/D.name.replace("psi5000", "psi2500").replace("psi20000", "psi2500")), "V = "))
    good = True
    for where in (0, 1):                                                                                   # the fault in the group that made the start, then in the one that only uses it
        for name, change, word in faults:
            with tempfile.TemporaryDirectory() as d:
                F = second(J, short, Path(d))
                if change:
                    change(next(D for D in sorted(F[where].iterdir()) if D.name.startswith("EXC")))
                good &= say(f"{F[where].parent.name}: {name}", W.logs(F, 4, short)[4], word)
    for name, change, word in (("no start anywhere", lambda F: shutil.rmtree(F[0]/f"start_{short}"), "0 starts"), ("a second start", lambda F: shutil.copytree(F[0]/f"start_{short}", F[1]/f"start_{short}"), "2 starts"),
                               ("a passed group without a day", lambda F: (shutil.rmtree(next(F[0].glob("RAND-H3*"))), (F[0].parent/"PASSED").write_text("")), "has passed with"), ("a passed group, whole", lambda F: (F[0].parent/"PASSED").write_text(""), None)):
        with tempfile.TemporaryDirectory() as d:
            F = second(J, short, Path(d))
            change(F)
            try:
                bad = W.logs(F, 4, short)[4]
            except ValueError as e:
                bad = [str(e)]
            good &= say(name, bad, word)
    return good


def second(J, short, d):
    """Copies of the case's finished jobs, and a second group at V = 5,000 made from them."""
    A, B = d/"a/jobs", d/"b/jobs"
    for D in J.glob(f"*_{short}"):
        if (D/"done.json").exists():
            shutil.copytree(D, A/D.name, ignore=shutil.ignore_patterns("*.log"))
            if D.name.startswith(("EXC", "PROP")):
                E = B/D.name.replace("psi20000", "psi5000")
                shutil.copytree(D, E, ignore=shutil.ignore_patterns("*.log"))
                r = W.row(E/"day.jsonl")
                r["budget"]["value"] = 5000.
                (E/"day.jsonl").write_text(json.dumps(r), encoding="utf-8")
    return [A, B]


def in_code(J, short):
    """Faults of the calculation: a forecast that sees the day itself, one that leaves a day out, eta from all readings."""
    from ptid.method import model as mm, probe
    from ptid.runs import households as H
    users = next(c for c in vars(H).values() if isinstance(c, type) and "forecast" in vars(c))
    real = probe.forecast

    def today(self, t):
        return self.B.pre[[t-96*d for d in range(0, t//96+1)]].mean(axis=0)

    def late(self, t):
        return self.B.pre[[t-96*d for d in range(2, t//96+1)]].mean(axis=0)

    def drop(data, fp, fq, hour):
        return real({k: v[24:] for k, v in data.items()}, fp[24:], fq[24:], hour)
    good = True
    for name, where, word in (("no fault", None, None), ("the customers' forecast holds the hour itself", (users, "forecast", today), "sees what comes later"), ("the customers' forecast leaves out a day", (users, "forecast", late), "a customer's forecast"),
                              ("the method's forecast leaves out a day", (probe, "forecast", drop), "the method's forecast"), ("eta from all readings", (mm, "ETA_HOURS", None), "H of the day's tree")):
        if where is None:
            bad = W.check([J], 4, short, (1,))["problems"]
        else:
            with patch.object(*where):
                bad = W.check([J], 4, short, (1,))["problems"]
        good &= say(name, bad, word)
    return good


if __name__ == "__main__":
    J, short = Path(sys.argv[1]), sys.argv[2]
    part = sys.argv[3:] or ["logs", "code"]
    ok = all([f(J, short) for k, f in (("logs", in_logs), ("code", in_code)) if k in part])
    print("WINDOW TESTS PASSED" if ok else "WINDOW TESTS FAILED")
    sys.exit(not ok)
