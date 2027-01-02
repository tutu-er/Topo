"""The gates of the queue (gate.py): what is missing, changed or refused must hold the gate, and a held gate must hold what is behind it.

    python -B effectiveness/test_gate.py [RUNS [real]]        RUNS (runs_mirror): also the real checks on stored groups, and faults in copies of them (about a minute)"""
import json
import shutil
import sys
import tempfile
from pathlib import Path
from unittest.mock import patch

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent), str(HERE.parent/"remaining")]
import eff_job  # noqa: E402
import gate as G  # noqa: E402
import jobqueue as Q  # noqa: E402
import matched  # noqa: E402
from validation import settings as S  # noqa: E402


def refused(f, *a):
    try:
        f(*a)
    except (G.Refused, S.Refused) as x:
        return str(x)
    raise AssertionError("not refused")


def plans(root):
    """The plan files as the server has them after the installation: the study's own, with the gates in "after"."""
    with patch.dict("os.environ", {"EFF_HOME": "/h"}):
        made = eff_job.groups("/h/EFin", "/h/code", G.PIN, "/h")
    for g, x in made.items():
        (root/f"{g}.json").write_text(json.dumps(x))
        if g in G.RELEASES:
            with patch("builtins.print", lambda t: (root/f"{g}.json").write_text(t)):
                G.main("release", root/f"{g}.json")
    with patch("builtins.print"):
        G.plan("/h/EFin4", "/h/code", root, "/h")
    return Q.load(sorted(root.glob("*.json")))


def test_the_register_is_the_plan(tmp):
    """Two lists written apart: the protocol's (validation/settings.py) and that of the plan files."""
    J, P = plans(tmp)
    for g in S.EFFECT:
        assert sorted(j["id"] for j in P[g]["jobs"]) == S.registered(g), g
        assert {"_".join(j.split("_")[-3:]) for j in S.registered(g)} == matched.cases(g)
    for g, (groups, full) in G.GATES.items():
        assert P[g]["after"] == list(groups) and P[g]["priority"] < min(P[x]["priority"] for x in groups)
        assert len(P[g]["jobs"]) == 1+full*(8 if g.endswith("81") else 40), g


def test_nothing_starts_without_its_gate(tmp):
    """The queue's own rule on the real plan files: everything done but one gate, and the group behind it stays; with the gate it starts."""
    J, P = plans(tmp)
    for g, gate in G.RELEASES.items():
        state = {k: "done" for k, j in J.items() if j["group"] != g}
        rest = set(P)-{g, gate}
        assert Q.pick(J, P, state, rest, set(), 1e9) is None, g
        assert Q.pick(J, P, state, rest, {gate}, 1e9) is None, "a held gate"
        assert Q.pick(J, P, state, rest | {gate}, set(), 1e9)["group"] == g
        for other in P[g]["after"]:
            assert Q.pick(J, P, state, rest | {gate} - {other} if other == gate else (rest | {gate})-{other}, set(), 1e9) is None, (g, other)
    a = {k: "done" for k, j in J.items() if j["group"] == "EFDa81"}                                       # seed 81 has just passed: its gate is the first to start, nothing of seeds 82-86
    got = []
    while (j := Q.pick(J, P, a, {"EFDa81", "EFV81", "EFV8286"}, set(), 1e9)) and len(got) < 200:
        a[j["key"]] = "live"
        got.append(j["group"])
    assert got[:9] == ["EFGa81"]*9 and not {"EFDa8286", "EFDb8286", "EFMc8286"} & set(got), got[:12]


def made_up(tmp, gate="EFGa81"):
    """A gate whose checks have all held, on days that are only names."""
    groups, full = G.GATES[gate]
    R = tmp/"PIPE"
    (R/"plan").mkdir(parents=True)
    for g in groups:
        (R/"plan"/f"{g}.json").write_text(json.dumps(dict(jobs=[dict(id=j) for j in S.registered(g)])))
        for j in S.registered(g):
            D = R/g/"jobs"/j
            D.mkdir(parents=True)
            out = G.OUTPUTS["start" if j.startswith("start") else "day"]
            for x in out:
                (D/x).write_text(f"{j} {x}")
            (D/"done.json").write_text(json.dumps(dict(job=j, commit=G.PIN, outputs={x: G.sha(D/x) for x in out})))
        (R/g/"PASSED").write_text("x")
    for j, a in G.jobs(gate).items():
        D = R/gate/"jobs"/j
        D.mkdir(parents=True)
        r = dict(job=j, held=True, check=a[0])
        if a[0] == "records":
            r.update(group=groups[-1], done=G.complete(tmp, groups[-1]))
        else:
            c, P = a[-1], [f"PROP_{t}_{a[-1]}" for g in groups for t in S.EFFECT[g]["value"]]
            r.update(case=c, done={g: G.done(tmp, g, c) for g in groups})
            n = sum(x.endswith("_"+c) and not x.startswith("start") for g in groups for x in S.registered(g))
            (D/"window.json").write_text(json.dumps([dict(case=c, days=n, replayed=P, H_end={p: [1, 1] for p in P}, hours_tested=[0, 1, 7, 13, 19, 23], problems=[], eta=.04, eta_of_a_day_more=.05, largest_difference=0.)]))
        (D/"done.json").write_text(json.dumps(r))
    return R


def edit(p, f):
    x = json.loads(p.read_text())
    y = f(x)
    p.write_text(json.dumps(x if y is None else y))


def test_the_verdict(tmp):
    faults = {
        "a check has not run": (lambda R: shutil.rmtree(R/"EFGb81/jobs/window_M1_0_s81"), "checks missing"),
        "a check has not ended": (lambda R: (R/"EFGb81/jobs/window_M1_0_s81/done.json").unlink(), "has not ended"),
        "a check of another gate": (lambda R: (R/"EFGb81/jobs/window_M1_0_s82").mkdir(), "beyond the register"),
        "one case checked twice, another not": (lambda R: edit(R/"EFGb81/jobs/window_M1_0_s81/done.json", lambda r: r.update(case="M0_0_s81")), "another case"),
        "a problem in the window": (lambda R: edit(R/"EFGb81/jobs/window_M0_1_s81/window.json", lambda r: r[0]["problems"].append("eta")), "problems ['eta']"),
        "the day at V = 5,000 was not replayed": (lambda R: edit(R/"EFGb81/jobs/window_M0_1_s81/window.json", lambda r: r[0].update(replayed=r[0]["replayed"][:1])), "replayed"),
        "a day less in the window": (lambda R: edit(R/"EFGb81/jobs/window_M0_1_s81/window.json", lambda r: r[0].update(days=12)), "12 of 15 days"),
        "the records did not hold": (lambda R: edit(R/"EFGb81/jobs/records_EFDb81/done.json", lambda r: r.update(held=False)), "records_EFDb81"),
        "a day came later": (lambda R: edit(R/"EFDb81/jobs/EXC1_psi5000_M0_0_s81/done.json", lambda r: r.update(seconds=1)), "changed since"),
        "a day of the other value came later": (lambda R: edit(R/"EFDa81/jobs/EXC1_psi20000_M0_0_s81/done.json", lambda r: r.update(seconds=1)), "changed since"),
        "the group has not passed": (lambda R: (R/"EFDb81/PASSED").unlink(), "has not passed"),
        "a day is missing": (lambda R: shutil.rmtree(R/"EFDb81/jobs/RAND-H4_psi5000_M0_0_s81"), "lacks 1: RAND-H4_psi5000_M0_0_s81"),
        "a case is missing everywhere, and in the plan": (lambda R: [shutil.rmtree(p) for p in (R/"EFDb81/jobs").glob("*_M2s_1_s81")]+[edit(R/"plan/EFDb81.json", lambda r: r.update(jobs=[j for j in r["jobs"] if not j["id"].endswith("M2s_1_s81")]))],
                                                          "the plan file lacks 7"),
        "a job without done.json": (lambda R: (R/"EFDb81/jobs/RAND-H4_psi5000_M0_0_s81/done.json").unlink(), "no done.json"),
        "a file was changed": (lambda R: (R/"EFDa81/jobs/NOORD_M0_0_s81/day.jsonl").write_text("other"), "not the file that the job wrote"),
        "another code": (lambda R: edit(R/"EFDa81/jobs/NOORD_M0_0_s81/done.json", lambda r: r.update(commit="0"*40)), "code 00000000"),
        "an output less": (lambda R: edit(R/"EFDa81/jobs/NOORD_M0_0_s81/done.json", lambda r: r["outputs"].pop("world.json") and None), "outputs")}
    made_up(tmp/"good", "EFGb81")
    G.verdict(tmp/"good/PIPE/EFGb81", "EFGb81", tmp/"good")
    for k, (name, (f, word)) in enumerate(faults.items()):
        R = tmp/f"bad{k}"
        shutil.copytree(tmp/"good", R)
        f(R/"PIPE")
        say = refused(G.verdict, R/"PIPE/EFGb81", "EFGb81", R)
        assert word in say, (name, say)
        assert G.main("verdict", str(R/"PIPE/EFGb81"), "EFGb81", str(R)) == 3
        shutil.rmtree(R)
    print(f"  {len(faults)} faults held the gate")


def real(runs, tmp):
    """The `records` check on a stored group of rule days, then on copies with one fault each."""
    runs = Path(runs)
    src = tmp/"src"
    for g in ("EFMb81", "EFV81"):
        shutil.copytree(runs/"PIPE"/g, src/"PIPE"/g)
    shutil.copytree(runs/"EVID/facts", src/"EVID/facts")
    (src/"PIPE/plan").mkdir()
    for g in ("EFMb81", "EFV81"):
        (src/f"PIPE/plan/{g}.json").write_text(json.dumps(dict(jobs=[dict(id=j) for j in S.registered(g)])))
    redo = lambda D: edit(D/"done.json", lambda r: r["outputs"].update({x: G.sha(D/x) for x in r["outputs"]}))

    def twin(R):
        """Repetition 2 is a copy of repetition 1, with the right name and digests."""
        a, b = (R/f"PIPE/EFMb81/jobs/RAND-H{k}_psi1250_M0_0_s81" for k in (1, 2))
        r = json.loads((a/"day.jsonl").read_text(encoding="utf-8"))
        r["splits"]["1"]["baseline"]["rep"] = 2
        (b/"day.jsonl").write_text(json.dumps(r), encoding="utf-8")
        shutil.copy(a/"end.json", b/"end.json")
        redo(b)

    def drawn(R):
        D = R/"PIPE/EFMb81/jobs/EXC1_psi1250_M0_0_s81"
        edit(D/"world.json", lambda r: r.update(sha256="0"*64))
        redo(D)

    def capped(R):
        D = R/"PIPE/EFMb81/jobs/EXC1_psi1250_M0_0_s81"
        r = json.loads((D/"day.jsonl").read_text(encoding="utf-8"))
        r["budget"]["value"] = 1250.5
        (D/"day.jsonl").write_text(json.dumps(r), encoding="utf-8")
        redo(D)
    for name, f, word in (("as stored", None, None), ("another V in the row", capped, "validation package refuses"), ("a repetition twice", twin, "same orders"), ("another world", drawn, "other data or noise"),
                          ("a day is missing", lambda R: shutil.rmtree(R/"PIPE/EFMb81/jobs/EXC1_psi1250_M0_0_s81"), "lacks 1")):
        R = tmp/"one"
        shutil.copytree(src, R)
        D = R/"gate"
        D.mkdir()
        if f is None:
            r = G.records(D, "EFMb81", R)
            assert (r["days"], r["rule_days"], len(r["done"])) == (48, 48, 48)
        else:
            f(R)
            say = refused(G.records, D, "EFMb81", R)
            assert word in say, (name, say)
        print("  real:", name, "held" if f is None else "refused")
        shutil.rmtree(R)


if __name__ == "__main__":
    for name, f in list(globals().items()):
        if name.startswith("test_") and sys.argv[2:] != ["real"]:
            with tempfile.TemporaryDirectory() as t:
                f(Path(t))
            print("ok", name)
    if len(sys.argv) > 1:
        with tempfile.TemporaryDirectory() as t:
            real(sys.argv[1], Path(t))
        print("ok the real checks")
