"""The two real-feeder case studies: F101 and F34, scenario 0, load x 3 (README.md in this folder). No search and no new run: stored results are read, checked and shown.

  settings FOLDER             FOLDER/settings.json: screening rules, resources, search and solver settings, read from the code itself
  collect PIPE OUT.json       the two cases from the six stored runs: trees, accuracy, orders, solver, and the score of every line on the stored readings
  table CASES.json FOLDER     FOLDER/table.md, FOLDER/table.tex and FOLDER/runs.sha256 (the stored run files used)
  figure CASES.json FOLDER    FOLDER/figures/f101_topology.pdf and .png
  verify PIPE CASES.json FOLDER    everything above made again in a temporary folder and compared with what is stored; also against RESULTS_X3M.md

PIPE: the folder of the run archive that holds the groups X3MA, X3MB. How to call it: run.sh. A line is the set of customers it feeds. MAST accuracy: the share of customers in the largest
subtree that the found and the true tree have in common, the feeder's head kept (ptid/method/mast.py)."""

import hashlib
import json
import os
import re
import sys
import tempfile
from dataclasses import asdict, replace
from pathlib import Path

HERE = Path(__file__).resolve().parent
CASES, GROUP, COMMIT = (("F101", 0), ("F34", 0)), "X3MB", "eb22a6aceee341a31f6636486c6f219cc11bdff9"
METHODS = ("PROP 5+0", "NOORD 5+1", "PROP 5+1")
RUNS = {"PROP 5+0": "start", "NOORD 5+1": "noord", "PROP 5+1": "proposed"}
plain = lambda T: [sorted(map(int, C)) for C in sorted(T, key=lambda C: (-len(C), min(C)))]
acc = lambda q: 100*q["kept"]/q["n"]


def install():
    os.environ.update(PTID_PENALTY="p2", PTID_ETA_HOURS="120", PIPE_REPAIR="1")          # as in the runs; read when ptid is imported
    import sf_tool
    sf_tool.install()


# ------------------------------------------------------------------ settings, from the code
def settings(folder):
    install()
    import robustness as R
    from ptid.cases import edp_feeder as E
    from ptid.method import model as MO
    from ptid.runs import households as HH, main_cases as mc, node_study as NS, probe_cert as P, screened_case as SC
    S = mc.arm_settings(mc.limits("mid"))
    day = {k: v for k, v in asdict(S["VAL0"]).items() if v != asdict(S["WGT"])[k]}
    up, down = HH.prices()
    D = mc.DERS["mg_balanced"]
    out = dict(
        code=dict(branch="exp/edp_screened_20261226", commit=COMMIT, made_with="Python 3.11, gurobipy 13.0.0, one thread per run"),
        cases=dict(feeders={x: SC.BASES[x] for x, _ in CASES}, scenario=0, seed=81, load_scale=SC.KINDS["S3M"], passive_days=5, sixth_day="without orders (NOORD) or with orders (PROP)"),
        screening=dict(mean_demand_at_least_kw=E.SCREEN_KW, over_first_hours=E.SCREEN_HOURS, applied_to="the recorded demand, before scaling, noise and resources", line_at_least_ohm=SC.DROP_BELOW),
        measurements=dict(voltage_noise=SC.make("F101S3M", 81, 0).v_noise, power_factor=list(mc.PF_RANGE), fuse_kw=mc.FUSE_KW),
        resources=dict(name="M-Adaptive", probability=D["share"], pv_kwp=list(D["kwp"]), battery_kw=list(D["bat_kw"]), battery_hours=D["hours"], scale="s = min(1, 3 E / E_ref), E the recorded kWh a day over the first five days",
                       e_ref_kwh_a_day=SC.E_REF, contracted_import_kw=D["import_kw"], control="self-consumption, half charge at the start, unity power factor", battery_model_version=HH.BATTERY_VERSION),
        orders=dict(offers_each_way=HH.SIZES, smallest_kw=HH.MIN_KW, price_up_cny_kwh=up, price_down_cny_kwh=down, cap_share_of_mean_demand=P.AGG_SHARE, cap_version=P.CAP_VERSION, customers_an_hour_at_most=12,
                    solver_seconds=P.ORDER_SECONDS, solver_gap=P.ORDER_GAP),
        decision_margin=dict(m=NS.M, meaning="score units, ln 100: a question is closed and a line certified from this lead on"),
        search_start_and_day_end=dict(arm="WGT (PROP)", settings=asdict(S["WGT"]), penalty="p2, eta from the first 120 hours",
                                      run_budget=[dict(until_run_age_s=None if a == float("inf") else a, limit_per_node_problem_s=b) for a, b in R.STEPS], question_and_certificate_problems_s=60, miqp_gap=1e-4, threads=1, builders_r_hat="checked and repaired (remaining/rhat_repair.py)"),
        search_inside_the_day=dict(arm="VAL0", differs_from_WGT_in=day, switches="START_CLIMB=0, SWITCH_CLIMB=0"),
        day_end="DUAL: one search from new trees, one from the day's leading tree, both with WGT's limits (leader_fixed.py --dual --arms D --loop-arm WG --dual-limits WGT); the tree with the lower score H is the result")
    assert out["screening"] == dict(out["screening"], mean_demand_at_least_kw=.05, over_first_hours=120, line_at_least_ohm=.0005) and MO.PENALTY == "p2" and MO.ETA_HOURS == 120
    (Path(folder)/"settings.json").write_text(json.dumps(out, indent=1)+"\n", encoding="utf-8", newline="\n")
    print("settings.json")


# ------------------------------------------------------------------ the stored runs
def row(path):
    r, = [json.loads(x) for x in open(path, encoding="utf-8") if x.strip()]
    return r


def solver(log):
    """The node and tree problems of the searches that build trees; those that only prepare the day's questions apart. A problem not proved to be solved (status 2) was stopped at its limit."""
    L = [(w, s) for w, S in log.items() for s in S if s["kind"] in ("node", "tree") and s.get("step") != "certificate" and w != "certificate"]
    search, ask = [z for z in L if z[1]["step"] != "questions"], [z for z in L if z[1]["step"] == "questions"]
    bad = lambda L: [dict(search=w[:1], step=s["step"], seconds=round(s["seconds"]), gap=round(s["gap"], 2)) for w, s in L if s["status"] != 2]
    return dict(solves=len(search), stopped=bad(search), question_solves=len(ask), question_stopped=bad(ask))


def collect(pipe, out):
    install()
    import probed_baselines as PB
    import rf_model as RM
    from ptid.method.mast import agreement
    from ptid.method.model import Fitter
    from ptid.method.sets import canonical
    from ptid.runs import screened_case as SC
    from ptid.runs.node_study import Simulator
    jobs, res = Path(pipe)/GROUP/"jobs", []
    want = dict(reversed(x.split()) for x in (Path(pipe)/GROUP/"SHA256SUMS").read_text(encoding="utf-8").splitlines())
    want = {k.lstrip("*./"): v for k, v in want.items()}
    for x, k in CASES:
        f = replace(SC.make(x+"S3M", 81, k), hours=144)
        truth, files = canonical(f.truth()[0]), {}
        D = {m: jobs/f"{q}_{x}S3M_{k}" for m, q in RUNS.items()}
        for d in D.values():
            assert json.loads((d/"done.json").read_text())["commit"] == COMMIT, d
            for p in sorted(d.iterdir()):
                name = p.relative_to(Path(pipe)/GROUP).as_posix()
                h = hashlib.sha256(p.read_bytes()).hexdigest()
                assert want.get(name, h) == h, f"{name} differs from SHA256SUMS"
                files[name] = dict(sha256=h, listed=name in want)
        start = row(D["PROP 5+0"]/"start.jsonl")["splits"]["1"]
        day = {m: row(D[m]/"day.jsonl")["splits"]["1"] for m in METHODS[1:]}
        end = {m: json.loads((D[m]/"end.json").read_text())[f.name] for m in METHODS[1:]}
        trees = {"PROP 5+0": start["start"]["tree"], **{m: e["trees"]["D"] for m, e in end.items()}}
        trees = {m: canonical(tuple(t) for t in T) for m, T in trees.items()}
        assert all(plain(v["start"]["tree"]) == plain(trees["PROP 5+0"]) for v in day.values()), "the days do not begin with the 5 + 0 tree"
        assert len({(D[m]/"world.json").read_text() for m in METHODS[1:]}) == 1, "two worlds"
        last = {m: canonical(tuple(t) for t in e["trees"]["logged"]) for m, e in end.items()}
        g = f.mg()
        c = dict(feeder=x, scenario=k, name=f.name, n=f.n, truth=plain(truth), microgrids=[int(i) for i in g[0].nonzero()[0]], pv_kwp=round(float(g[1][g[0]].sum()), 1), battery_kw=round(float(g[3][g[0]].sum()), 1), files=files, methods={})
        for m, T in trees.items():
            d, _, kept = agreement(T, truth, f.n)
            kept = sorted(int(i) for i in kept if i < f.n)
            q = dict(n=f.n, kept=len(kept), agree=kept, tree=plain(T), true=len(truth), found=len(set(T) & set(truth)), false=len(set(T)-set(truth)))
            if m in end:
                e, z = end[m], end[m]["cert_source"]["D"]
                q.update(solver(e["solve_log"]))
                z = dict(e["logged_certs"], **z["full"]) if z["logged"] else e["outcomes"]["D"][1]
                q.update(certified=z["certified"], false_certified=z["full_wrong"], path=e["why"]["D"]["path"], both_searches_agree=e["why"]["D"]["identical"], last_hour=dict(tree=plain(last[m]), kept=f.n-agreement(last[m], truth, f.n)[0]))
            else:
                q.update(solver(dict(start=start["start"]["solve_log"])), certified=sum(map(bool, start["start"]["certified"])), false_certified=start["start"]["wrong"])
            c["methods"][m] = q
        H = day["PROP 5+1"]["days"][0]
        hourly = [h["solver"] for h in H["hourly"]]
        c["order_problems"] = dict(solves=len(hourly), proved=sum(h["status"] == "optimal" for h in hourly), median_gap_percent=round(100*sorted(h["bound"]/h["J"]-1 for h in hourly)[len(hourly)//2]))
        orders = [(int(i), v) for h in H["hourly"] for i, v in (h["order"] or {}).items()]
        c["orders"] = dict(orders=len(orders), customers=len({i for i, _ in orders}), committed=round(H["cost"], 2), settled=round(H["settled"], 2), kwh=round(H["kwh_delivered"], 1))
        # the score of trees on the stored readings: evaluation only. H = RSS / (2 sigma^2) + beta x lines; the lower the better
        c["score"] = {}
        for m in METHODS:
            data = Simulator(replace(f, hours=120)).history() if m == "PROP 5+0" else PB.probed_data(f, day[m])
            model = RM.model(data)
            near = [T for T in (trees[m], last.get(m)) if T]
            fit = Fitter(model, canonical([*truth, *(t for T in near for t in T)]))
            score = lambda T: fit.rss(canonical(T))[0]/2+model.beta*len(T)
            s = dict(beta=round(model.beta, 4), without={}, found=round(score(trees[m])-score(truth), 3))
            if m in end:
                for w, stored in (("D", end[m]["why"]["D"]["H"]), ("logged", end[m]["H_logged"])):
                    assert abs(score(canonical(tuple(t) for t in end[m]["trees"][w]))-stored) < 2e-3, (x, m, w, "not the run's score")
                s["last_hour_less_result"] = round(score(last[m])-score(trees[m]), 3)
            for i, C in enumerate(plain(truth)):                       # what the readings lose when one true line is taken out of the true tree
                s["without"]["ABCDEFGHIJ"[i]] = round(score([t for t in truth if t != tuple(C)])-score(truth), 2)
            root = max(truth, key=len)                                 # the longest true line, in the found tree: with it less without it
            s["longest_in_found"] = round(score([t for t in trees[m] if t != root])-score([*(t for t in trees[m] if t != root), root]), 3)
            c["score"][m] = s
        res.append(c)
        print(x, {m: (q["kept"], q["found"], q["false"], len(q["stopped"]), q["solves"]) for m, q in c["methods"].items()}, c["orders"], json.dumps(c["score"]), {m: c["methods"][m].get("last_hour", {}).get("kept") for m in METHODS}, flush=True)
    Path(out).write_text(json.dumps(dict(commit=COMMIT, cases=res), indent=1)+"\n", encoding="utf-8", newline="\n")


# ------------------------------------------------------------------ the table
def table(cases, folder):
    C = json.loads(Path(cases).read_text(encoding="utf-8"))["cases"]
    sign = lambda v, minus="-": f"{v:+.1f}".replace("-", minus)
    md = ["# Two selected real-feeder cases: MAST accuracy with and without probing", "",
          "Written by `case_study.py table`. F101 and F34, scenario 0, load x 3. **Selected illustrative cases** (`README.md`): not an average and not a proof. MAST accuracy, % (customers kept / all).", "",
          "| feeder | customers | PROP 5+0 | NOORD 5+1 | PROP 5+1 | gain of the orders (PROP - NOORD), points | gain of the probing day (PROP 5+1 - 5+0), points |", "|---|---:|---:|---:|---:|---:|---:|"]
    tex = ["% written by case_study.py table; do not edit", r"\begin{tabular}{@{}lrrrrrr@{}}", r"\toprule",
           r"& & \multicolumn{3}{c}{MAST accuracy (\%)} & \multicolumn{2}{c}{Gain of PROP 5\,+\,1 (points)}\\", r"\cmidrule(lr){3-5}\cmidrule(l){6-7}",
           r"Feeder & Customers & PROP 5\,+\,0 & NOORD 5\,+\,1 & PROP 5\,+\,1 & over NOORD & over 5\,+\,0\\", r"\midrule"]
    for c in C:
        q = [c["methods"][m] for m in METHODS]
        a = [acc(z) for z in q]
        md.append(f"| {c['feeder']} | {c['n']} | "+" | ".join(f"{v:.1f} ({z['kept']})" for v, z in zip(a, q))+f" | **{sign(a[2]-a[1])}** | {sign(a[2]-a[0])} |")
        tex.append(f"{c['feeder']} & {c['n']} & "+" & ".join(f"{v:.1f}" for v in a)+f" & ${sign(a[2]-a[1])}$ & ${sign(a[2]-a[0])}$"+r"\\")
    tex += [r"\bottomrule", r"\end{tabular}"]
    md += ["", "PROP 5+0: five days of readings. NOORD 5+1: a sixth day without orders. PROP 5+1: the same sixth day with orders. Same demand, noise and start tree in both days.", "", "Behind these numbers:", "",
           "| feeder | method | true lines found exactly | false lines | certified true / false lines | solver problems of the tree searches stopped at a limit / all |", "|---|---|---:|---:|---:|---:|"]
    for c in C:
        md += [f"| {c['feeder']} | {m} | {z['found']} of {z['true']} | {z['false']} | {z['certified']} / {z['false_certified']} | {len(z['stopped'])} / {z['solves']} |" for m, z in c["methods"].items()]
    md += ["", "| feeder | orders | customers with orders | CNY committed / settled | kWh delivered |", "|---|---:|---:|---:|---:|"]
    md += [f"| {c['feeder']} | {o['orders']} | {o['customers']} of {len(c['microgrids'])} microgrids | {o['committed']:.0f} / {o['settled']:.0f} | {o['kwh']:.1f} |" for c in C for o in [c["orders"]]]
    md += ["", "How well the readings support each true line: what the score H gets worse by when the line is taken out of the true tree (m = 4.6 counts as decided; below 0 the readings do not show the line).", "",
           "| feeder | line | customers | PROP 5+0 | NOORD 5+1 | PROP 5+1 | found exactly by |", "|---|---|---:|---:|---:|---:|---|"]
    for c in C:
        for i, T in enumerate(c["truth"]):
            k = "ABCDEFGHIJ"[i]
            who = [m for m, z in c["methods"].items() if T in z["tree"]]
            md.append(f"| {c['feeder']} | {k} | {len(T)} | "+" | ".join(sign(c["score"][m]["without"][k]) for m in METHODS)+f" | {'all three' if len(who) == 3 else ', '.join(who) or 'none'} |")
    (Path(folder)/"table.md").write_text("\n".join(md)+"\n", encoding="utf-8", newline="\n")
    (Path(folder)/"table.tex").write_text("\n".join(tex)+"\n", encoding="utf-8", newline="\n")
    sums = [f"{v['sha256']}  {k}" for c in C for k, v in sorted(c["files"].items()) if v["listed"] and k.rsplit("/", 1)[1] in ("start.jsonl", "day.jsonl", "end.json", "world.json")]
    (Path(folder)/"runs.sha256").write_text("\n".join(sums)+"\n", encoding="utf-8", newline="\n")
    print("table.md, table.tex, runs.sha256")


# ------------------------------------------------------------------ the figure
def figure(cases, folder):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "DejaVu Sans"], "font.size": 7.5, "pdf.fonttype": 42, "svg.hashsalt": "f101"})
    BLUE, ORANGE, INK, GRAY, PALE = "#257de0", "#f47230", "#191919", "#5f5f5c", "#b9b9b4"
    c, = [c for c in json.loads(Path(cases).read_text(encoding="utf-8"))["cases"] if c["feeder"] == "F101"]
    n, truth = c["n"], [frozenset(T) for T in c["truth"]]
    # one place for every customer in all four trees: the customers of one innermost line side by side, those that a method moves next to where they go
    inner = {i: min((k for k, T in enumerate(truth) if i in T), key=lambda k: len(truth[k]), default=-1) for i in range(n)}
    first = lambda i: min(truth[inner[i]])
    like = lambda T: max(truth, key=lambda U: len(T & U)/len(T | U))
    moved = {i for m in METHODS for T in map(frozenset, c["methods"][m]["tree"]) for i in like(T)-T}
    order, x, at = sorted((i for i in range(n) if inner[i] >= 0), key=lambda i: (first(i), (i in moved) != (first(i) > 20), i)), {}, 0.
    for a, b in zip([None]+order[:-1], order):
        at += 0 if a is None else 1. if inner[a] == inner[b] else 1.9
        x[b] = at
    width, name = at, "ABCDEFGHIJ"
    depth = lambda T, S: sum(T < U for U in S)
    mid = lambda T: (min(x[i] for i in T)+max(x[i] for i in T))/2
    Y = {T: 3.-depth(T, truth) for T in truth}
    P = {T: (mid(T), Y[T]) for T in truth}
    HEAD = (width/2, 4.)
    dot = {i: (x[i], 0.) if i in x else (HEAD[0]-4.5, HEAD[1]) for i in range(n)}        # the customer at the head itself stays there
    panels = [("Ground truth", None)]+[(t, c["methods"][m]) for t, m in (("5 + 0: five passive days", "PROP 5+0"), ("NOORD 5 + 1: a sixth day without orders", "NOORD 5+1"), ("PROP 5 + 1: a sixth day with orders", "PROP 5+1"))]
    before = {frozenset(T) for m in METHODS[:2] for T in c["methods"][m]["tree"]}
    fig, axs = plt.subplots(2, 2, figsize=(7.16, 4.1), gridspec_kw=dict(hspace=.20, wspace=.05, left=.005, right=.995, top=.95, bottom=.105))
    for ax, tag, (title, q) in zip(axs.flat, "abcd", panels):
        tree = truth if q is None else [frozenset(T) for T in q["tree"]]
        agree = set(range(n)) if q is None else set(q["agree"])
        place = {T: P[like(T)] for T in tree}
        assert len(set(place.values())) == len(tree), "two lines at one place"
        up = lambda S: min((T for T in tree if S < T), key=len, default=None)
        xy = lambda T: HEAD if T is None else place[T]
        off = {}
        for i in range(n):                                                     # service cables
            u = up(frozenset([i]))
            right = None if inner[i] < 0 else truth[inner[i]]
            wrong = q is not None and (None if u is None else like(u)) != right
            ax.plot(*zip(xy(u), dot[i]), color=ORANGE if wrong else PALE, lw=1.1 if wrong else .5, zorder=3 if wrong else 1, solid_capstyle="round")
            ax.plot(*dot[i], "o", ms=3.3, mfc=INK if i in agree else "white", mec=INK if i in agree else GRAY, mew=.7, zorder=5)
            if wrong:
                off.setdefault(right, []).append(i)
        for I in off.values():
            ax.text(sum(x[i] for i in I)/len(I), -.2, ", ".join(map(str, I)), ha="center", va="top", fontsize=6.2, color=INK)
        for T in tree:
            gained, exact = q is not None and T in truth and T not in before, T in truth
            col = BLUE if gained else INK
            ax.plot(*zip(xy(up(T)), place[T]), color=col, lw=3. if gained else 1.6, zorder=2, solid_capstyle="round")
            ax.plot(*place[T], "s" if exact else "D", ms=6.4 if gained else 4.6, mfc=col if exact else "white", mec=col if exact else ORANGE, mew=1.3, zorder=6)
            k, (a, b) = name[truth.index(like(T))], place[T]
            left = k in "BE"
            ax.text(a+(-1. if left else 1.), b+.1, k+(f": {len(T)}" if q is None else "" if exact else f": {len(T)} of {len(like(T))}"), ha="right" if left else "left", va="bottom", fontsize=7.5, fontweight="bold" if gained else "normal", zorder=7)
        for T in truth:                                                        # a true line that is not there
            if T not in [like(U) for U in tree]:
                ax.plot(*P[T], "s", ms=6.4, mfc="white", mec=ORANGE, mew=1.2, zorder=6)
                ax.plot(*zip(HEAD, P[T]), color=ORANGE, lw=1.4, ls=(0, (2, 1.6)), zorder=2)
                ax.text(P[T][0], P[T][1]-.2, f"{name[truth.index(T)]} missing", ha="center", va="top", fontsize=7.5)
        ax.plot(*HEAD, "^", ms=7, color=INK, zorder=6)
        ax.text(HEAD[0]+1., HEAD[1]+.02, "feeder head", ha="left", va="center", fontsize=6.8, color=GRAY)
        ax.set_title(f"({tag}) {title}", loc="left", fontsize=8, pad=3, fontweight="bold")
        ax.text(width+2.4, 3.72, "39 customers, 5 lines" if q is None else f"{acc(q):.1f}%", ha="right", va="center", fontsize=7.5 if q is None else 12, fontweight="normal" if q is None else "bold")
        if q is not None:
            ax.text(width+2.4, 3.27, f"{q['kept']} of {n} customers", ha="right", va="center", fontsize=6.8, color=GRAY)
        ax.set(xlim=(-1.2, width+2.6), ylim=(-.62, 4.3))
        ax.axis("off")
    L = [Line2D([], [], color=BLUE, lw=3, marker="s", ms=6, label="line found only with orders"), Line2D([], [], color=INK, lw=1.6, marker="s", ms=4.6, label="line found exactly"),
         Line2D([], [], color=INK, lw=1.6, marker="D", mfc="white", mec=ORANGE, mew=1.3, ms=4.6, label="line found, group not complete"), Line2D([], [], color=ORANGE, lw=1.4, ls=(0, (2, 1.6)), marker="s", mfc="white", mec=ORANGE, ms=6, label="true line missing"),
         Line2D([], [], color=ORANGE, lw=1.1, marker="o", mfc="white", mec=GRAY, ms=3.4, label="customer at the wrong junction (number)"), Line2D([], [], color=INK, ls="", marker="o", ms=3.4, label="customer counted by MAST"),
         Line2D([], [], color=GRAY, ls="", marker="o", mfc="white", ms=3.4, label="customer not counted")]
    fig.legend(handles=L, loc="lower center", ncol=4, frameon=False, fontsize=6.9, handletextpad=.6, columnspacing=1.6, handlelength=2.2, bbox_to_anchor=(.5, -.005), labelspacing=.45)
    out = Path(folder)/"figures"
    out.mkdir(exist_ok=True)
    fig.savefig(out/"f101_topology.pdf", metadata={"CreationDate": None})
    fig.savefig(out/"f101_topology.png", dpi=300, metadata={"Software": None})
    print("figures/f101_topology.pdf and .png")


# ------------------------------------------------------------------ the check
def verify(pipe, cases, folder):
    """Everything again from the runs, byte for byte, and against the runs' own records and the study's report."""
    folder, ok = Path(folder), []
    say = lambda t, good, more="": (ok.append(bool(good)), print("ok   " if good else "WRONG", t, more, flush=True))
    with tempfile.TemporaryDirectory() as t:
        settings(t), collect(pipe, Path(t)/"cases.json"), table(Path(t)/"cases.json", t), figure(Path(t)/"cases.json", t)
        for a in ("settings.json", "table.md", "table.tex", "runs.sha256", "figures/f101_topology.pdf", "figures/f101_topology.png"):
            say(f"{a} is made again, byte for byte", (folder/a).read_bytes() == (Path(t)/a).read_bytes())
        say("the cases file is made again", Path(cases).read_bytes() == (Path(t)/"cases.json").read_bytes())
    C, S = json.loads(Path(cases).read_text(encoding="utf-8"))["cases"], json.loads((folder/"settings.json").read_text(encoding="utf-8"))
    report = (HERE.parent/"RESULTS_X3M.md").read_text(encoding="utf-8")
    for c in C:
        a = [acc(c["methods"][m]) for m in METHODS]
        want = f"| {c['feeder']}_{c['scenario']} | {a[0]:.1f} | {a[1]:.1f} | {a[2]:.1f} | {a[2]-a[1]:+.1f} | " + "; ".join(f"{q['found']} ({q['true']}) / {q['false']}" for q in c["methods"].values())
        say(f"{c['feeder']}: accuracy and lines as in RESULTS_X3M.md", want in report, want)
        for q in RUNS.values():
            D = Path(pipe)/GROUP/"jobs"/f"{q}_{c['feeder']}S3M_{c['scenario']}"
            d = json.loads((D/"done.json").read_text())
            say(f"{D.name}: outputs have the sums the server wrote", all(hashlib.sha256((D/k).read_bytes()).hexdigest() == v for k, v in d["outputs"].items()) and d["commit"] == COMMIT)
            if q == "start":
                continue
            w = row(D/"day.jsonl")["splits"]["1"]["switches"]
            R, V = w["refit"], dict(S["search_start_and_day_end"]["settings"], **S["search_inside_the_day"]["differs_from_WGT_in"])
            o = S["orders"]
            say(f"{D.name}: the run's own settings are those of settings.json", all(V[k] == v for k, v in R.items()) and w["code"] == dict(commit=COMMIT, dirty=False) and w["lead_margin"] == S["decision_margin"]["m"] and
                (w["order_seconds"], w["order_gap"], w["cap"], w["world"]["prices"], w["world"]["sizes"], w["world"]["battery_world"]["version"]) ==
                (o["solver_seconds"], o["solver_gap"], dict(version=o["cap_version"], share=o["cap_share_of_mean_demand"]), [o["price_up_cny_kwh"], o["price_down_cny_kwh"]], o["offers_each_way"], S["resources"]["battery_model_version"]))
    text = "".join(p.read_text(encoding="utf-8") for p in folder.rglob("*") if p.suffix in (".md", ".tex", ".json", ".py", ".sh"))
    say("no local path, address or e-mail in the folder", not re.search(r"[A-Z]:[\\\\/](?!/)\w|/home/\w|/Users/\w|\b\d{1,3}(\.\d{1,3}){3}\b|\w@\w+\.\w", text))
    print("ALL CHECKS PASSED" if all(ok) else "SOMETHING IS WRONG", len(ok))
    return 0 if all(ok) else 1


if __name__ == "__main__":
    a = sys.argv[1:]
    sys.exit(dict(settings=settings, collect=collect, table=table, figure=figure, verify=verify)[a[0]](*a[1:]))
