"""Collect every stored tree the paper reports into one file of per-case measures.

Reads the run folders copied from the server (RUNS below) and writes OUT/paper_data.json: one record per (case, point,
method, repetition) with the accuracy measures, the certificate counts, the solver status and, for probing days, the
economics; and OUT/provenance.json: the source files with their md5, code commit and resource-model version. Every
number of the paper's tables and figures is computed from these two files by make_tables.py and make_figures.py.

Accuracy is measured here again from the stored trees with one function for all methods (the MAST of
ptid.method.mast, main_cases.right_paths), not copied from the readouts. Checks made on the way (any failure stops):
  - the same data: on every case and length, eta, N and the nine builder trees of the ablation rows equal those of the
    SB rows and of the builder rows; Park's and Flynn's data_md5 equals the builder rows';
  - the certificates, counted by one definition for every experiment (experiments/node_miqp/certificates/certificates.py): only
    junction lines of the found tree; `certified`: true ones, `false_cert`: false ones, None where no full check is stored;
    a full check is used only if it tested exactly the false junction lines of the tree.
Seeds 81-86 only; any other seed stops the script.

    PYTHONPATH=<topology_study at fbe496d> python -B collect.py passive|probing|robust|feeders|transfer|value|layouts|days|ablations|load|join RUNS OUT
"""
import glob
import hashlib
import json
import os
import sys
from collections import Counter, defaultdict
from multiprocessing import Pool
from pathlib import Path

from ptid.method.labels import grouping
from ptid.method.sets import canonical
from ptid.runs import main_cases as mc

sys.path.append(str(Path(__file__).resolve().parents[2]/"experiments/node_miqp/certificates"))
import certificates as K  # noqa: E402
import order_gap  # noqa: E402

SEEDS = range(81, 87)
CASES, SOURCES = {}, {}


def case(name):
    _, _, pool, layout, draw, _, s = name.split("_")
    if pool != "dev" or int(s[1:]) not in SEEDS:
        raise SystemExit(f"refused: {name}")
    if name not in CASES:
        CASES[name] = mc.make_main(layout, int(s[1:]), int(draw), pool)
    return CASES[name]


def cabinet_lines(T):
    T = [frozenset(C) for C in T]
    return {L for L in T if sum(C < L for C in T) >= 2}


def measures(name, tree):
    f = case(name)
    T = canonical(g for g in (grouping(tuple(C), f.n) for C in tree) if g)
    roots = [tuple(rl) for rl in f.root_lines()]
    truth, got = set(canonical(f.truth()[0])), set(T)
    right, n = mc.right_paths(T, f)
    rb, nb = mc.right_paths(T, f, sorted({i for rl in roots for i in rl}))
    cab = cabinet_lines(T)
    found = sum(r in got for r in roots)
    false_cab = sum(tuple(sorted(L)) not in truth for L in cab)
    # every cabinet line of the tree is a found true cabinet line or a false line (exhaustive, exclusive); it need not
    # hold for an unfinished tree, whose true cabinet line can hold fewer than two lines; asserted for certified trees
    split = found == sum(frozenset(r) in cab for r in roots) and len(cab) == found+false_cab
    if not split:                       # a true line that is no cabinet line can hold two lines because a false line lies inside it: every count is right
        lines, true = {frozenset(L) for L in got}, {frozenset(L) for L in truth}
        more = (cab & true)-{frozenset(r) for r in roots}
        split = bool(more) and all(any(L < M for L in lines-true) for M in more) and len(cab) == found+false_cab+len(more) \
            and all(frozenset(r) in cab for r in roots if r in got)
    return dict(n=n, kept=int(n-mc.mast_metrics(T, f)["mast_distance"]), right=int(right), rb=int(rb), nb=int(nb),
                cab=found, cabs=len(roots), false_cab=false_cab, split=split, false=len(got-truth), missed=len(truth-got),
                f1=2*len(got & truth)/(len(got)+len(truth)) if got or truth else 1., exact=int(got == truth))


def rec(name, point, method, tree, rep=1, **kw):
    f = case(name)
    _, _, _, layout, draw, _, s = name.split("_")
    m = measures(name, tree) if tree is not None else \
        dict(n=f.n, kept=0, right=0, rb=0, nb=0, cab=0, cabs=len(f.root_lines()), false_cab=0, false=0,
             missed=len(f.truth()[0]), f1=0., exact=0, failed=1)
    if tree is None:
        m["nb"] = len({i for rl in f.root_lines() for i in rl})
    return dict(case=name, layout=layout, set="M" if layout[0] == "M" else "A", draw=int(draw), seed=int(s[1:]),
                point=point, method=method, rep=rep, **m, **kw)


def certs(name, tree, flags, full):
    """The certificate counts of a stored tree. flags: its answers for the true junction lines (None: the method makes no certificates; empty: the case has no such line); full: its full check or None."""
    if flags is None:
        return {}
    q = K.of_tree(K.facts(case(name)), tree, flags, full)
    return dict(certified=q["certified"], false_cert=q["false_cert"], cert_untested=q["untested"], cert_outside=q["outside"])


def rows(path, label, **note):
    raw = open(path, "rb").read()
    out = [json.loads(x) for x in raw.decode("utf-8").splitlines() if x.strip()]
    source(path, raw, label, len(out), **note)
    return out


def ends(path, label, **note):
    raw = open(path, "rb").read()
    out = json.loads(raw)
    source(path, raw, label, len(out), **note)
    return out


def source(path, raw, label, n, **note):
    SOURCES[os.path.relpath(path, RUNS).replace("\\", "/")] = dict(md5=hashlib.md5(raw).hexdigest(), records=n,
                                                                    label=label, **note)


def solves(log):
    """Topology node and tree MIQPs of a solve log: proved, stopped, the largest gap of a stopped one (H units)."""
    xs = [x for x in log if x["kind"] in ("node", "tree") and x.get("step") != "certificate"]
    gaps = [x["gap"] for x in xs if x["status"] != 2]
    return dict(miqps=len(xs), stopped=len(gaps), max_gap=max((g for g in gaps if g is not None), default=0.),
                unknown_gap=sum(g is None for g in gaps))


def passes(name, start, ps):
    """Per pass: H and the meters kept after the start, the Re-selection, the swaps and the polish; what each did."""
    out = []
    for p in ps:
        g = p["log"]
        kept = {k: measures(name, T)["kept"] for k, T in g["trees"].items()}
        lines = {k: len({tuple(sorted(C)) for C in T}) for k, T in g["trees"].items()}
        out.append(dict(H=g["H"], kept=kept, lines=lines, added=len(p["added"]), swaps=p["swaps"], polish=p["polish"],
                        times=p.get("times")))
    return out


def dual(e, name, point, method, rep=1, day=None, **kw):
    """The reported tree of a probing day. day: the day's row, which holds the answers where the reported tree is the day's own."""
    src = e["cert_source"]["D"]
    c = dict(e["logged_certs"], **src["full"]) if src["logged"] else e["outcomes"]["D"][1]
    topo = [x for k, log in e["solve_log"].items() if k != "certificate" for x in log]
    r = rec(name, point, method, e["trees"]["D"], rep, **certs(name, e["trees"]["D"], *K.day_answers(e, day)), false_cert_lines=c["full"], cert_reused=bool(src["logged"]),
            solver=solves(topo), dual_seconds=e["seconds"], path=e["why"]["D"]["path"],
            kept_TN=measures(name, e["trees"]["N:every"])["kept"], kept_TL=measures(name, e["trees"]["L:every"])["kept"],
            kept_leader=measures(name, e["trees"]["L0"])["kept"], kept_first=measures(name, e["trees"]["N0"])["kept"],
            beta=e["penalty"]["beta"], **kw)
    assert r["split"] and r["cab"] == c["found"] and r["false_cab"] == c["false_cabinets"], (name, method, rep)
    return r


def economics(r, cap_kw):
    """The day's purchases. cap_kw: the case's aggregate power cap (kW), from the plan-following days' logs."""
    S = r["splits"]["1"]
    day, = S["days"]
    H = day["hourly"]
    orders = [(int(j), u) for h in H for j, u in (h.get("order") or {}).items()]
    kw = [sum(abs(u) for u in h["order"].values()) for h in H if h.get("order")]
    D = [h["delivery"] for h in H if h.get("delivery")]
    sv = [h["solver"] for h in H if h.get("solver")]
    asked = [h["hour"] for h in H if h["asked"]]            # the hours whose leader is new
    spent = [h["cost"] or 0. for h in H]
    return dict(settled=day["settled"], committed=day["cost"], kwh=day["kwh"], kwh_delivered=day["kwh_delivered"],
                hours=day["hours"], orders=len(orders), users=len({j for j, _ in orders}),
                up=sum(u > 0 for _, u in orders), down=sum(u < 0 for _, u in orders), cap_kw=cap_kw,
                at_cap=sum(x >= cap_kw-1e-3 for x in kw), util=[round(x/cap_kw, 4) for x in kw],
                at_twelve=sum(len(h["order"]) >= 12 for h in H if h.get("order")),
                over_twelve=sum(len(h["order"]) > 12 for h in H if h.get("order")), most=max((len(h["order"]) for h in H if h.get("order")), default=0),
                short=sum(d.get("kwh_short") or 0 for d in D), over=sum(d.get("kwh_over") or 0 for d in D),
                accepted=sum(d.get("kwh_accepted") or 0 for d in D),
                violations=[sum(d["violations"][i] for d in D if d.get("violations")) for i in range(3)],
                at_limit=dict(sum((Counter(d.get("at_limit") or {}) for d in D), Counter())),
                stop=dict(Counter(h["baseline"]["stop"] for h in H if "baseline" in h)),
                exc_status=dict(Counter(s for h in H for s in (h.get("baseline") or {}).get("status", []) or [])),
                order_status=dict(Counter(s.get("status") for s in sv)),
                order_gaps=[round(order_gap.over_bound(s["J"], s["bound"]), 4) for s in sv if s.get("status") == "time limit"],
                leader_changes=asked, spent_after=sum(spent[asked[-1]:]) if asked else None,
                open_start=len(H[0]["open"]), open_last=len(H[-1]["open"]), hourly_cost=[round(x, 2) for x in spent], day_seconds=S.get("seconds"))


def J(*p):
    return os.path.join(RUNS, *p)


def passive(R, checks):
    log = {}
    # ---------------------------------------------------------------- passive: PROP and its ablations (code a1672e9)
    builders, model = {}, {}
    p = J("PAPER", "passive_full.json")                     # the full check of PROP's 8 + 0 and 6 + 0 trees (certificates): every tree with a false junction line
    full = json.load(open(p, encoding="utf-8"))
    SOURCES["PAPER/passive_full.json"] = dict(md5=hashlib.md5(open(p, "rb").read()).hexdigest(), records=2, label="full false-certificate check, PROP 8 + 0 and 6 + 0", code="fbe496d", version="no orders")
    full = {(c["case"], d): K.row_check(c["lines"]) for d in (8, 6) for c in full[f"d{d}_E2P_s8186.jsonl"]["cases"]}
    for d in (8, 6):
        for r in rows(J("E2P", f"d{d}_E2P_s8186.jsonl"), f"PROP and ablations {d} + 0", code="a1672e9", version="no orders"):
            name = r["feeder"]["name"]
            builders[name, d] = {k: canonical(tuple(C) for C in T) for k, T in r["builder_trees"].items()}
            model[name, d] = (r["penalty"]["eta"], r["penalty"]["N"])
            for arm, key in (("WGT", "PROP"), ("W0T", "PROP-price"), ("W0NT", "PROP-price-reselect"),
                             ("WGBT", "PROP-nodeMIQP")):
                a = r["arms"][arm]
                x = rec(name, f"{d}+0", key, a["tree"], **certs(name, a["tree"], a["certified"], full.get((name, d)) if arm == "WGT" else None), solver=solves(a["solve_log"]),
                        seconds=a["seconds"], beta=r["penalty"]["beta"], stop=a["stop"], npass=len(a["passes"]),
                        wide=[[w["children"], w["status"]] for w in a["wide_nodes"]],
                        first_kept=measures(name, a["passes"][0]["log"]["trees"]["start"])["kept"])
                if arm == "WGT":
                    x["passes"] = passes(name, None, a["passes"])
                    x["node_solves"] = [[s["size"], s["seconds"], s["status"]] for s in a["solve_log"]
                                        if s["kind"] == "node" and s["step"] == "generation"]
                R.append(x)
    begin = defaultdict(list)                                # the full check of a 5 + 0 tree is in the log of every probing day that begins from it
    for path in sorted(glob.glob(J("P13", "*", "jobs", "*", "day.jsonl"))):
        r = json.loads(open(path, encoding="utf-8").read())
        begin[r["feeder"]].append((r["splits"]["1"]["start"]["tree"], K.start_check(open(os.path.join(os.path.dirname(path), "wrong.log"), encoding="utf-8").read())))
    for q in ("8182", "8384", "8586"):
        for r in rows(J("WGT_full", "parts", f"starts_WGT_s{q}.jsonl"), "PROP 5 + 0", code="a6f837c", version="no orders"):
            s = r["splits"]["1"]["start"]
            assert s["hours"] == 120
            known = begin[r["feeder"]]
            assert all(canonical(tuple(C) for C in T) == canonical(tuple(C) for C in s["tree"]) and c == known[0][1] for T, c in known), r["feeder"]
            checks["5 + 0 trees with a full check"] += bool(known)
            R.append(rec(r["feeder"], "5+0", "PROP", s["tree"], **certs(r["feeder"], s["tree"], s["certified"], known[0][1] if known else None),
                         solver=solves(s["solve_log"]), seconds=r["splits"]["1"]["seconds"]))
    # ------------------------------------------------------------------------------------- passive: SB and builders
    for d in (8, 6, 5):
        for r in rows(J("P1_apply", "ref", f"d{d}_SBP2_s8186.jsonl"), f"SB {d} + 0", version="no orders"):
            name, a = r["feeder"]["name"], r["arms"]["SB"]
            if (name, d) in model:
                assert model[name, d] == (r["penalty"]["eta"], r["penalty"]["N"]), (name, d)
                checks["SB rows with PROP's eta and N"] += 1
            R.append(rec(name, f"{d}+0", "SB", a["tree"], seconds=a["seconds"]))
        md5 = {}
        for r in rows(J("P1_apply", f"bt_apply_d{d}.jsonl"), f"tree builders {d} + 0", code=None, version="no orders"):
            name = r["feeder"]
            md5[name] = r["data_md5"]
            if (name, d) in builders:
                assert {k: canonical(tuple(C) for C in T) for k, T in r["nine"].items()} == builders[name, d], (name, d)
                checks["builder rows with PROP's nine trees"] += 1
            nine = {k: rec(name, f"{d}+0", f"builder {k}", T) for k, T in r["nine"].items()}
            R.extend(nine.values())
            best = max(nine.values(), key=lambda x: (x["kept"], x["f1"]))
            R.append(dict(best, method="best builder"))
            for b, key in (("rnj", "RNJ-t"), ("rg", "RG-t")):
                T = r["trees"][b][f"{r['tol'][b]:g}"] if isinstance(r["trees"][b], dict) else r["trees"][b]
                R.append(rec(name, f"{d}+0", key, T, tol=r["tol"][b]))
        log[f"md5 {d}"] = md5
    for r in rows(J("P1_apply", "ref", "park_s8486.jsonl"), "Park et al. 84-86", version="no orders"):
        p, d = r["methods"]["park"], r["days"]
        assert r["data_md5"] == log[f"md5 {d}"][r["feeder"]]
        checks["Park rows with the builders' data"] += 1
        R.append(rec(r["feeder"], f"{d}+0", "Park", p["tree"] if p["status"] == "ok" else None, seconds=p["seconds"]))
    for path in sorted(glob.glob(J("P1_apply", "fl_apply_*.jsonl"))+glob.glob(J("P1_apply", "fl_insample_*.jsonl"))):
        for r in rows(path, "Flynn et al., calibrated", version="no orders"):
            p, d = r["calibrated"]["flynn"], r["days"]
            assert r["data_md5"] == log[f"md5 {d}"][r["feeder"]]
            checks["Flynn rows with the builders' data"] += 1
            R.append(rec(r["feeder"], f"{d}+0", "Flynn", p["tree"] if p["status"] == "ok" else None))
    # --------------------------------------------------- four other layouts, 8 + 0 (code arm WG: 240 s node MIQPs)
    for path, arm, key in (("d8_WG_regime_s8186.jsonl", "WG", "WG-240s"), ("d8_SBP2_regime_s8186.jsonl", "SB", "SB")):
        for r in rows(J("P1_apply", "ref", path), f"other layouts, {key}", version="no orders"):
            a = r["arms"][arm]
            R.append(rec(r["feeder"]["name"], "8+0 other", key, a["tree"], seconds=a["seconds"],
                         **certs(r["feeder"]["name"], a["tree"], a.get("certified"), None), solver=solves(a.get("solve_log", []))))
    for r in rows(J("P1_apply", "bt_apply_regime_d8.jsonl"), "other layouts, builders", version="no orders"):
        for b, key in (("rnj", "RNJ-t"), ("rg", "RG-t")):
            T = r["trees"][b][f"{r['tol'][b]:g}"] if isinstance(r["trees"][b], dict) else r["trees"][b]
            R.append(rec(r["feeder"], "8+0 other", key, T, tol=r["tol"][b]))


ADOPTED = dict(code="d10a7409", version="M: battery 2; adopted limits (cap 3)")


def adopted_cap(name):
    """The power limit of an hour's order (kW) with the settings adopted on 2026-12-28: 0.2 kW a customer, rounded to whole kW, at least 1."""
    return float(max(1, round(.2*case(name).n)))


def adopted_day(folder, name, point, method, rep=1, value=20000.):
    """The record of one probing day with the adopted settings. A day with a customer limit, a budget or another power limit stops the script."""
    with open(os.path.join(folder, "day.jsonl"), encoding="utf-8") as g:
        r, = (json.loads(x) for x in g if x.strip())
    e = json.load(open(os.path.join(folder, "end.json"), encoding="utf-8"))[name]
    S, cap = r["splits"]["1"], adopted_cap(name)
    day, = S["days"]
    assert r["feeder"] == name and len(day["hourly"]) == 24 and r["budget"] == dict(homes=None, cap_hour=None, cap_day=None, value=value), folder
    assert all(abs(h["baseline"]["cap_kw"]-cap) < 1e-9 for h in day["hourly"] if "baseline" in h), folder
    assert all(sum(map(abs, h["order"].values())) <= cap+2e-3 for h in day["hourly"] if h.get("order")), folder
    if method not in ("PROP",):
        assert (S["baseline"]["rule"], S["baseline"]["rep"]) == (method, rep), folder
    return dict(dual(e, name, point, method, rep, day=day), **economics(r, cap))


def jobs(group, label):
    """{folder name: folder} of a group of the queue that has passed; its SHA256SUMS is the source."""
    assert os.path.exists(J("PIPE", group, "PASSED")), group
    D = {os.path.basename(x): x for x in glob.glob(J("PIPE", group, "jobs", "*"))}
    p = J("PIPE", group, "SHA256SUMS")
    source(p, open(p, "rb").read(), label+", digests of the group's files", len(D), **ADOPTED)
    return D


def short(name):
    _, _, _, layout, draw, _, s = name.split("_")
    return f"{layout}_{draw}_{s}"


def probing(R, checks):
    """One probing day after five passive days (5 + 1), DUAL day ends: NOORD, PROP, RAND-H, RAND-F, EXC with the adopted settings; and PROP's days with
    the earlier limits (25% of the mean demand, 12 customers, budgets) at the point "5+1 earlier limits"."""
    noord = {r["feeder"]: r["splits"]["1"]["days"][0] for r in rows(J("P1_closedR", "x5_WGTnoord_s8186.jsonl"), "NOORD 5 + 1, days", code="a6f837c", version="no orders")}
    for name, e in ends(J("P1_closedR", "end_WGTnoord_s8186.json"), "NOORD 5 + 1, DUAL ends", code="a6f837c",
                        version="no orders (M: battery 1, cap 1; equivalence to 2/2 verified)").items():
        R.append(dual(e, name, "5+1", "NOORD", day=noord[name]))
    new, rules = {}, {}
    for g in ("81", "8286"):
        new.update(jobs("CLN"+g, "PROP 5 + 1, days and DUAL ends"))
        rules.update(jobs("BMK"+g, "RAND-H, RAND-F, EXC 5 + 1, days and DUAL ends"))
    assert len(new) == 96 and len(rules) == 768 and len(noord) == 96
    for name in sorted(noord):
        R.append(adopted_day(new["new_"+short(name)], name, "5+1", "PROP"))
        for rule, n in (("RAND-H", 5), ("RAND-F", 2), ("EXC", 1)):
            R.extend(adopted_day(rules[f"{rule}{i}_{short(name)}"], name, "5+1", rule, i) for i in range(1, n+1))
    checks["probing days with the adopted settings"] = 96+768
    cap = {}
    for path in glob.glob(J("P13", "*", "jobs", "EXC*", "day.jsonl")):
        r = json.loads(open(path, encoding="utf-8").read())
        cap[r["feeder"]] = next(h["baseline"]["cap_kw"] for h in r["splits"]["1"]["days"][0]["hourly"] if "baseline" in h)
    for part in ("P13S81", "P13S82to86"):
        note = dict(version="M: battery 2, cap 2; earlier limits")
        e = ends(J("P13", part, "prop_end.json"), "PROP 5 + 1, earlier limits, DUAL ends", code="a6f837c (A) / 90e65e0, fbe496d (M)", **note)
        for r in rows(J("P13", part, "plan.jsonl"), "PROP 5 + 1, earlier limits, days", **note):
            n = r["feeder"]
            R.append(dict(dual(e[n], n, "5+1 earlier limits", "PROP", day=r["splits"]["1"]["days"][0]), **economics(r, cap[n])))


CONDITIONS = {"noise15": "8+0 noise x1.5", "noise20": "8+0 noise x2", "cable05": "8+0 cables x0.5", "cable20": "8+0 cables x2",
              "other": "8+0 other"}                                      # diagnostics/robustness.py's names


def _kept(x):
    return measures(*x)["kept"]


def robust(R, checks):
    """More voltage noise, other cabinet cables, other layouts, 8 + 0 (P3/PLAN_ROBUSTNESS.md): PROP, SB, the best builder."""
    X = [r for r in rows(J("ROB", "rows.jsonl"), "robustness 8 + 0, PROP and SB", code="fbe496d", version="no orders")]
    assert len({r["key"] for r in X}) == len(X) == 724 and not any(r.get("failed") for r in X)
    todo = [(r["feeder"]["name"], T) for r in X if r["condition"] in CONDITIONS for T in r["builder_trees"].values()]
    with Pool(6) as pool:                                      # the MAST of a poor tree takes a second or more
        kept = iter(pool.map(_kept, todo, chunksize=8))
    for r in X:
        if r["condition"] not in CONDITIONS:                   # the repeats at the normal condition: a check of the code
            checks["repeats at the normal condition"] += 1
            continue
        name, a, point = r["feeder"]["name"], r["arms"]["SB" if r["arm"] == "SB" else "WGT"], CONDITIONS[r["condition"]]
        k = [next(kept) for _ in r["builder_trees"]]
        if r["condition"] != "other" or r["arm"] == "PROP":
            R.append(rec(name, point, r["arm"], a["tree"], seconds=a["seconds"], solver=solves(a["solve_log"]),
                         **certs(name, a["tree"], a.get("certified"), K.row_check(r["false_cabinets"])),
                         H_found=r["H"]["found"], H_true=r["H"]["true"], cut=sum(r["budget"]["shortened"].values())))
        if r["arm"] == "PROP":
            R.append(rec(name, point, "best builder", list(r["builder_trees"].values())[k.index(max(k))]))


def feeders(R, checks):
    """Real feeders at 8, 12 and 16 passive days (P3/PLAN_REAL_FEEDERS.md), read by real_feeders.records (the notes' diagnostics
    on PYTHONPATH); point "<days>+0 real", set "R" (the seven feeders) or "I" (the IEEE feeder, shown apart). RF_repaired: the runs of
    2026-12-23 with 18 of 98 repeated after the solver fault of P3/NOTE_RHAT.md (remaining/rf_repeat.py merge)."""
    import real_feeders as RF
    note = dict(code="fbe496d", version="no orders")
    X = rows(J("RF_repaired", "rows.jsonl"), "real feeders, PROP and SB with the builders; 18 rows repeated with the repaired R-hat", **note)
    assert len({r["key"] for r in X}) == len(X) == 98 and not any(r.get("failed") for r in X)
    assert sum(bool(r.get("repaired")) for r in X) == 18
    rows(J("RF_repaired", "tuned.jsonl"), "real feeders, RNJ and RG with the paper's tolerances", **note)
    why = {w["key"]: w for w in rows(J("RF_repaired", "why.jsonl"), "real feeders, what makes PROP's wrong trees fit", **note)}
    for (d, method), Y in RF.records(J("RF_repaired", "base.jsonl"), J("RF_repaired"), 4).items():
        if method in ("X240", "visible lines"):
            continue
        for r in Y.values():
            q = dict(r, point=f"{d}+0 real", set="I" if r["layout"] == "FIEEE" else "R", method=dict(RG="RG-t", RNJ="RNJ-t").get(method, method),
                     solver={k: r.pop(k) for k in ("miqps", "stopped", "max_gap")})
            if method == "PROP" and not r["exact"]:
                q["why"] = why[f"{r['layout']}|{r['draw']}|{d}|PROP"]
                checks["wrong trees with a cause"] += 1
            R.append({k: v for k, v in q.items() if k not in ("miqps", "stopped", "max_gap", "lines")})
    checks["real-feeder records"] = sum(r["point"].endswith("real") for r in R)


TRANSFER = {"RNJ-t": "RNJ-t", "RG-t": "RG-t", "best builder": "best builder", "SB": "SB", "Algorithm 1": "PROP, one start", "both starts": "PROP, both starts"}


def transfer(R, checks):
    """Every method on the data of every rule at 5 + 1 (cleanup/PLAN_AB.md, part C), as cleanup/ab_read.py TRN read them; point "5+1 data <rule>". The day
    without orders is the stored one of TRA. The groups' SHA256SUMS are the sources."""
    for g, n in (("TRA81", 160), ("TRA8286", 800)):
        p = J("PIPE", g, "SHA256SUMS")
        source(p, open(p, "rb").read(), "every method on the data of the day without orders, digests of the group's files", n, code="fbe496d", version="no orders")
    for g, n in (("TRN81", 144), ("TRN8286", 720)):
        assert len(jobs(g, "every method on every rule's data")) == n
    for r in json.load(open(J("PIPE", "read_TRN.json"), encoding="utf-8"))["records"]:
        if r["method"] in TRANSFER:
            R.append(dict(r, method=TRANSFER[r["method"]], point=r["point"].replace("5+1 ", "5+1 data ")))
    seen = Counter((r["point"], r["method"]) for r in R)
    for d, k in (("NOORD", 1), ("RAND-H", 5), ("RAND-F", 2), ("EXC", 1), ("PROP", 1)):
        for m in TRANSFER.values():
            assert seen[f"5+1 data {d}", m] == 96*(1 if m == "SB" else k), (d, m, seen[f"5+1 data {d}", m])
    checks["transfer records"] = len(R)


def value(R, checks):
    """PROP's closed loop with a quarter and four times the value of evidence (cleanup/PLAN_AB.md, part A), all 96 cases; points "5+1 value x1/4" and "5+1 value x4"."""
    D = {**jobs("PSN81", "PROP 5 + 1 at two other values of evidence"), **jobs("PSN8286", "PROP 5 + 1 at two other values of evidence")}
    for f in sorted(D):
        k, layout, draw, s = f.split("_")
        name, = (json.loads(x)["feeder"] for x in open(os.path.join(D[f], "day.jsonl"), encoding="utf-8") if x.strip())
        assert short(name) == f"{layout}_{draw}_{s}", f
        R.append(adopted_day(D[f], name, "5+1 value "+dict(psi5000="x1/4", psi80000="x4")[k], "PROP", value=float(k[3:])))
    assert Counter(r["point"] for r in R) == {"5+1 value x1/4": 96, "5+1 value x4": 96}
    checks["value records"] = len(R)


def queued(R, groups, file, label, name):
    """The records of remaining/readout.py for one experiment of the queue, renamed by name(record) -> (point, method) or None."""
    for g, n in groups:
        p = J("PIPE", g, "SHA256SUMS")
        source(p, open(p, "rb").read(), label+", digests of the group's files", n, code="fbe496d", version="M: battery 2, cap 2" if "5 + 1" in label or "5 + 2" in label else "no orders")
    for r in json.load(open(J("PIPE", file), encoding="utf-8"))["records"]:
        k = name(r)
        if k:
            R.append(dict({a: b for a, b in r.items() if a != "evidence"}, point=k[0], method=k[1]))


def layouts(R, checks):
    """One probing day on the four other layouts (cleanup/PLAN_AB.md, part B; the runs without orders: remaining/PLAN_REMAINING.md, P1.2); points "<x>+<y> other".
    PROP's days with the earlier limits: "5+1 other, earlier limits". SB at 8 + 0 is in the robustness rows."""
    queued(R, (("LAY81", 48), ("LAY8286b", 240)), "read_LAY.json", "other layouts, 5 + 0, 6 + 0 and 5 + 1",
           lambda r: None if r["point"] == "8+0" else (r["point"]+" other"+(", earlier limits" if (r["point"], r["method"]) == ("5+1", "PROP") else ""), r["method"]))
    D = {**jobs("LYN81", "other layouts, PROP 5 + 1"), **jobs("LYN8286", "other layouts, PROP 5 + 1")}
    for name in sorted(r["case"] for r in R if r["point"] == "5+1 other" and r["method"] == "NOORD"):
        R.append(adopted_day(D["proposed_"+short(name)], name, "5+1 other", "PROP"))
    n = Counter((r["point"], r["method"]) for r in R)
    assert all(n[k] == 48 for k in (("5+0 other", "PROP"), ("6+0 other", "PROP"), ("5+1 other", "NOORD"), ("5+1 other", "PROP"), ("6+0 other", "SB"))), n
    checks["other-layout records"] = len(R)


def feeder_days(R, checks):
    """One, two and three probing days on the seven real feeders (remaining/PLAN_REMAINING.md, P1.1 and P1.1b), as remaining/readout.py EDP and multi_read.py read
    them; points "<x>+<y> real", set "R". multi_read.py read the first days again: they must be equal; 8 + 0 is in part feeders."""
    queued(R, (("EDP1", 5), ("EDP2", 45), ("EDP3", 20)), "read_EDP_81.json", "real feeders, 5 + 0, 6 + 0 and 5 + 1", lambda r: (r["point"]+" real", r["method"]))
    first = {(r["case"], r["point"], r["method"]): (r["kept"], r["right"], r["cab"], r["false"], r.get("certified")) for r in R}
    new = ("7+0", "5+2", "5+3")
    queued(R, (("EDM1", 32), ("EDM2", 52)), "read_EDM.json", "real feeders, 7 + 0, 5 + 2 and 5 + 3", lambda r: (r["point"]+" real", r["method"]) if r["point"] in new else None)
    again = {(r["case"], r["point"]+" real", r["method"]): (r["kept"], r["right"], r["cab"], r["false"], r.get("certified"))
             for r in json.load(open(J("PIPE", "read_EDM.json"), encoding="utf-8"))["records"] if r["point"] in ("5+0", "6+0", "5+1")}
    assert again and all(first[k] == v for k, v in again.items()), "the first days differ between the two readings"
    for r in R:
        r["set"] = "R"
    n = Counter((r["point"], r["method"]) for r in R)
    assert all(n[k] == 14 for k in (("5+0 real", "PROP"), ("6+0 real", "PROP"), ("7+0 real", "PROP"), ("6+0 real", "SB"), ("7+0 real", "SB"))
               + tuple((f"5+{d} real", m) for d in (1, 2, 3) for m in ("NOORD", "PROP"))), n
    checks["real-feeder probing records"] = len(R)


def days(R, checks):
    """More days under 1.5 times the noise (P3.1); points "<days>+0 long x<noise>", PROP and SB. Ten of the 32 cases keep their stored 8-day runs: join adds them."""
    queued(R, (("NOI81b", 120), ("NOI8286", 96)), "read_NOI.json", "longer records under noise x1.5",
           lambda r: (r["point"].split(" ")[0]+" long "+("x1.5" if "n1.5" in r["point"] else "x1"), r["method"]) if r["method"] in ("PROP", "SB") else None)
    checks["longer-record records"] = len(R)


def ablations(R, checks):
    """PROP without the vote pool and without swaps, 8 + 0 and 6 + 0 (P4.1), as remaining/readout.py ABL read them; and with a greedy union search in
    place of the node MIQP, 8, 6 and 5 + 0 (P4.3), as remaining/greedy_read.py read it."""
    queued(R, (("ABL81", 64), ("ABL8286", 320)), "read_ABL.json", "PROP without the vote pool, without swaps", lambda r: (r["point"], r["method"]))
    assert Counter((r["point"], r["method"]) for r in R) == {(d, m): 96 for d in ("8+0", "6+0") for m in ("PROP-votes", "PROP-swaps")}
    checks["vote and swap ablation records"] = n = len(R)
    queued(R, (("GRD81", 48), ("GRD8286", 240)), "read_GRD.json", "PROP with a greedy union search", lambda r: (r["point"], r["method"]))
    assert Counter((r["point"], r["method"]) for r in R[n:]) == {(d, "PROP-greedy"): 96 for d in ("8+0", "6+0", "5+0")}
    checks["greedy-search records"] = len(R)-n


def load(R, checks):
    """One unmetered load, 8 + 0 (P4.2), as remaining/readout.py UNM read it; points "8+0 load <place> <share>", PROP and SB."""
    queued(R, (("UNM81", 48),), "read_UNM.json", "one unmetered load, 8 + 0",
           lambda r: ("8+0 load "+" ".join(r["hidden"].split(":")[:2]), r["method"]) if r["method"] in ("PROP", "SB") else None)
    n = Counter((r["point"], r["method"]) for r in R)
    assert len(n) == 12 and set(n.values()) == {4}, n
    checks["unmetered-load records"] = len(R)


def main(part, runs, out):
    """part: passive, probing, robust, feeders, feeder_days, transfer, value, layouts, days, ablations, load (each writes OUT/part_<part>.json; they can run side by side) or join."""
    global RUNS
    RUNS = runs
    R, checks = [], Counter()
    if part != "join":
        dict(passive=passive, probing=probing, robust=robust, feeders=feeders, feeder_days=feeder_days, transfer=transfer, value=value, layouts=layouts, days=days, ablations=ablations, load=load)[part](R, checks)
        with open(os.path.join(out, f"part_{part}.json"), "w", encoding="utf-8", newline="\n") as g:
            json.dump(dict(rows=R, sources=SOURCES, checks=dict(checks)), g)
        print(part, len(R), dict(checks))
        return
    for part in ("passive", "probing", "robust", "feeders", "feeder_days", "transfer", "value", "layouts", "days", "ablations", "load"):
        x = json.load(open(os.path.join(out, f"part_{part}.json"), encoding="utf-8"))
        R += x["rows"]
        SOURCES.update(x["sources"])
        checks.update(x["checks"])
    at = lambda q: {(x["case"], x["method"]): x for x in R if x["point"] == q}
    want = set(at("18+0 long x1.5"))
    for q, old in (("8+0 long x1", "8+0"), ("8+0 long x1.5", "8+0 noise x1.5")):
        stored = at(old)
        R += [dict(stored[k], point=q) for k in sorted(want-set(at(q)))]
        assert set(at(q)) == want and len(want) == 64
    n = Counter((x["point"], x["method"]) for x in R)
    print(dict(checks))
    for k in sorted(n):
        print(k, n[k])
    with open(os.path.join(out, "paper_data.json"), "w", encoding="utf-8", newline="\n") as g:
        json.dump(R, g, allow_nan=False)
    with open(os.path.join(out, "provenance.json"), "w", encoding="utf-8", newline="\n") as g:
        json.dump(dict(sources=SOURCES, checks=dict(checks)), g, indent=1)


if __name__ == "__main__":
    main(*sys.argv[1:4])
