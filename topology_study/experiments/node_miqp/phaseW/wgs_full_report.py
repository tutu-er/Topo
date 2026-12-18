"""WG (and WS) against OPT, OPT-W0 and W1 beside, at the four registered points (EXPERIMENTS.md, "Decisions on the
consolidated plan and phase P0", D1, D3, D4; WG/WS registered c857b2e; R1's criteria as registered in phase R):
  8 + 0  the x + 0 rows (main_cases run --days 8);           6 + 0  the same at --days 6;
  5 + 0  the starts rows' start trees (day_replay starts);  5 + 1  DUAL's tree (leader_fixed --dual --arms D
         --loop-arm ARM: end_*.json trees.D), never the x5 row's own day-end tree (VAL0's end, a hybrid; D3).
Seed 81 and seeds 82-86 apart and pooled; the A and M sets apart and pooled. MAST accuracy first, then right paths,
behind cabinets, exact cabinet lines, exact trees, F1 and false lines, certificates. The M set's 5 + 1 days ran in the
old battery world (no state of charge; superseded by D20) and are marked so.

Certificates (D4: an unchecked certificate is never counted as verified correct), per tree, three classes:
  correct   certified true cabinet lines, from the source that certified exactly this tree;
  wrong     certified false cabinet lines by the full check (wrong_cert_check.py logs given with --wrong, matched to
            the tree by case, data hours and the whole tree with the unmetered-load leaf; DUAL's own check in
            end_*.json outcomes.D; a tree without a false cabinet line is checked by construction: 0);
  unchecked false cabinet lines with no full-check result. DUAL reuses the x5 day's certificates when its tree equals
            the day's tree on the meters (leader_fixed.job_dual); the reuse is valid only when the whole tree (the
            load leaf included) is the same: otherwise the tree is flagged "needs recomputation" and its certificates
            are neither correct nor checked.
R1 (phase R, registered before its rows; applied to WG/WS against OPT by c857b2e and D1), at each point, arm against
the reference on the same cases: comparable when MAST net >= -0.5% of meters and worse <= better + 2; right paths and
behind cabinets each >= -1 pt; exact trees >= -2; false lines <= +3; exact cabinet lines >= -1; certified >= -1; wrong
certificates (full check) <= the reference's; search-stopped trees <= the reference's + 2; all cases complete. Better:
comparable, a net MAST gain and more better cases than worse. A criterion that unchecked certificates could decide
either way is UNDECIDED (bounds: unchecked lines all correct / all wrong); the verdict is then "undecided", never pass.
wgs_report.py's seed-81 readings used node MIQPs stopped (<= +2) in place of search-stopped trees; shown apart.
Solver (D1, D23): node MIQPs proved / stopped, stopped gaps in H against m = 4.6 (solve_log; DUAL's records hold only
relative gaps), Re-selection and first-tree MIQPs stopped, and for every paired MAST difference whether it rests on
a search with a stopped solve; a proved-only sensitivity of the MAST comparison.

Run from a topology_study at ea6c5b7 or later (PYTHONPATH=., PTID_PENALTY=p2), one process:
    python -B wgs_full_report.py --arm OPT d8=F[,F] d6=F[,F] starts=F x5=F end=J --arm WG d8=... [--arm OPTW0 ...]
        [--arm W1 ...] [--ref OPT] [--wrong LOG [LOG ...]] [--seeds 81,82-86] > report.md
A tree's full check is its own file's, or (unless --own-checks-only) that of an identical tree (the unmetered-load leaf
and the model's load decision included) on the same data in another file, labelled so. Every key is optional; a point
is reported for the arms that have it. Several files per key are joined by commas;
a case's last row wins. Seeds above 92 are refused before any case is built."""
import argparse
import json
import math
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

from ptid.method.labels import grouping
from ptid.method.sets import canonical, laminar
from ptid.runs import main_cases as mc
from ptid.runs.node_study import grouping_f1

sys.path.insert(0, str(Path(mc.__file__).resolve().parents[2]/"experiments"/"node_miqp"/"diagnostics"))
from wrong_cert_check import false_cabinets      # noqa: E402  (read only: the full check's false cabinet lines)

M = 4.6                     # m, H units
TOPO = ("first_tree", "generation", "reselect", "swap", "pair_swap", "root_swap")
POINTS = ("8 + 0", "6 + 0", "5 + 0", "5 + 1")
KEYS = ("d8", "d6", "starts", "x5", "end")
OLD_M = "M (old battery world, superseded by D20)"
MAX_SEED = 92               # 93, 94 and above: confirmation seeds, never built here
OWN_ONLY = [False]          # --own-checks-only: a tree counts as checked only by its own file's full check


# ------------------------------------------------------------------ input
def seeds_of(spec):
    out = set()
    for part in filter(None, spec.split(",")):
        a, _, b = part.partition("-")
        out |= set(range(int(a), int(b or a)+1))
    return out


def seed(name):
    return int(name.rsplit("_s", 1)[1])


def short(name):
    p = name.split("_")
    return f"{p[3]}_{p[4]}_s{p[6][1:]}"


def group(name):
    return "M" if name.split("_")[3].startswith("M") else "A"


def read_rows(path):
    return [json.loads(x) for x in open(path, encoding="utf-8") if x.strip()]


CASES = {}


def case(name):
    if seed(name) > MAX_SEED:
        raise SystemExit(f"refused: {name} is a confirmation seed (> {MAX_SEED})")
    if name not in CASES:
        _, _, pool, layout, draw, _, s = name.split("_")
        CASES[name] = mc.make_main(layout, int(s[1:]), int(draw), pool)
    return CASES[name]


def rkey(e):
    """The registry key of a tree's certificates: the case, its data (passive hours, or the probing day's rebuilt data),
    the whole tree and the model's load decision as wrong_cert_check takes it (x + 0: the row's load_modelled; a
    probing tree: whether it records the load's place)."""
    data = "probed" if e["kind"] in ("day", "dual") else "passive"
    load = e.get("load") if e["kind"] == "x0" else e.get("load") is not None
    return e["name"], data, e["hours"], full(e["tree"]), load


def full(tree):
    """The whole tree (the unmetered-load leaf kept), as a hashable canonical family."""
    return canonical(tuple(C) for C in tree)


def on_meters(tree, n):
    """The meters' groupings (main_cases' rows: a line's meters, lines of fewer than 2 or all n meters dropped)."""
    return canonical(g for g in (grouping(tuple(C), n) for C in tree) if g)


def entry(kind, file, key, name, hours, tree, certified=None, row_wrong=None, log=None, seconds=0., **kw):
    return dict(kind=kind, file=file, key=key, name=name, hours=hours, tree=[list(C) for C in tree],
                certified=certified, row_wrong=row_wrong, log=log or [], seconds=seconds or 0., **kw)


def load_arm(label, specs, seeds):
    """{point: {case: entry}} and the x5 days {case: entry} (the registry's day trees) of one arm."""
    files = {k: [] for k in KEYS}
    for spec in specs:
        k, _, v = spec.partition("=")
        if k not in KEYS:
            raise SystemExit(f"--arm {label}: unknown key {k!r} (keys {KEYS})")
        files[k] += [p for p in v.split(",") if p]
    pts, x5days, x5starts, arms_seen, ends = defaultdict(dict), {}, {}, defaultdict(set), {}
    keep = lambda nm: seed(nm) in seeds
    for k, point in (("d8", "8 + 0"), ("d6", "6 + 0")):
        for path in files[k]:
            for r in read_rows(path):
                name = r["feeder"]["name"]
                if not keep(name):
                    continue
                if len(r["arms"]) != 1:
                    raise SystemExit(f"{path}: {name} holds {len(r['arms'])} arms; give one arm per row")
                (arm, x), = r["arms"].items()
                arms_seen[point].add(arm)
                pts[point][name] = entry("x0", Path(path).name, arm, name, r["feeder"]["hours"], x["tree"],
                                         x.get("certified"), None, x.get("solve_log"), x.get("seconds"),
                                         node_solves=x.get("node_solves") or [], stop=x.get("stop", ""),
                                         passes=x.get("passes") or [], load=r.get("load_modelled"))
    for path in files["starts"] + files["x5"]:
        is_x5 = path in files["x5"]
        for r in read_rows(path):
            name = r["feeder"]
            if not keep(name):
                continue
            S = r["splits"]["1"]
            s = S["start"]
            st = entry("start", Path(path).name, "start", name, S["hours"]-24, s["tree"], s.get("certified"),
                       s.get("wrong"), s.get("solve_log"), S.get("seconds") if not is_x5 else 0.,
                       load=s.get("load"), stop=(s.get("end_trace") or {}).get("stop", ""))
            if is_x5:
                x5starts[name] = st
                if S.get("days"):
                    d = S["days"][0]
                    x5days[name] = entry("day", Path(path).name, "day 1", name, S["hours"], d["tree"],
                                         d.get("certified"), d.get("wrong"), load=d.get("load"))
            else:
                pts["5 + 0"][name] = st
    if not files["starts"]:                     # the x5 rows' start is the starts row's start tree (day_replay)
        for name, st in x5starts.items():
            pts["5 + 0"][name] = dict(st, note="from the x5 row's start")
    for path in files["end"]:
        for name, rec in json.load(open(path, encoding="utf-8")).items():
            if not keep(name):
                continue
            ends[name] = rec
            pts["5 + 1"][name] = entry("dual", Path(path).name, "D", name, None, rec["trees"]["D"],
                                       seconds=rec.get("seconds"), rec=rec)
    return pts, x5days, x5starts, arms_seen, files


# ------------------------------------------------------------------ the full check's logs
WRONG = re.compile(r"WRONG: (\S+) (.+?): line of (\d+) meters (\[[^\]]*\])")
SECTION = re.compile(r"^== (\S+): (\d+) Algorithm 1 rows, (\d+) probing rows")
TALLY = re.compile(r"^\| ([^|]+?) \| (\d+) \| (\d+) \| (\d+) \|")


def parse_wrong(paths):
    """{file basename: {"tally": {key: (trees, false, wrong)}, "wrong": {(case, key): [line, ...]}, "log": path}}; a
    file checked twice keeps its last section."""
    out = {}
    for path in paths:
        cur = None
        for line in open(path, encoding="utf-8", errors="replace"):
            m = SECTION.match(line.strip())
            if m:
                cur = dict(tally={}, wrong=defaultdict(list), log=Path(path).name)
                out[Path(m.group(1)).name] = cur
                continue
            if cur is None:
                continue
            m = TALLY.match(line.strip())
            if m and m.group(1) not in ("arm / side", "---"):
                cur["tally"][m.group(1).strip()] = tuple(int(m.group(i)) for i in (2, 3, 4))
                continue
            m = WRONG.search(line)
            if m:
                key = m.group(2).split(": ")[-1]
                cur["wrong"][(m.group(1), key)].append(json.loads(m.group(4)))
            elif line.startswith("== ") or line.startswith("+ ") or line.startswith("exit"):
                cur = None
    return out


def registry(arms, logs):
    """{(case, data hours, whole tree): (wrong lines, source)} for every loaded tree the logs' full check covered
    (the file's key checked, with as many trees as the loaded file holds for that key)."""
    reg, notes = {}, []
    by_file = defaultdict(list)
    for lab, A in arms.items():
        for point, cs in A["pts"].items():
            for e in cs.values():
                if e["kind"] in ("x0", "start"):
                    by_file[e["file"]].append(e)
        for e in list(A["x5days"].values()) + list(A["x5starts"].values()):
            by_file[e["file"]].append(e)
    for fname, es in by_file.items():
        sec = logs.get(fname)
        if not sec:
            continue
        seen = {}
        for e in es:
            seen[(e["name"], e["key"])] = e
        count = Counter(k for _, k in seen)
        for key, n in count.items():
            t = sec["tally"].get(key)
            if t is None:
                continue
            if t[0] < n:
                notes.append(f"{fname} ({sec['log']}): the check covered {t[0]} '{key}' trees, the file here holds {n}: "
                             f"its trees are left unchecked")
                continue
            for (name, k), e in seen.items():
                if k == key:
                    reg.setdefault(rkey(e), []).append((sec["wrong"].get((name, key), []),
                                                         f"{sec['log']}: {fname} {key}", fname))
    return reg, notes


# ------------------------------------------------------------------ measures
def solver(e):
    """Search solves of one tree: node MIQPs (proved, stopped, stopped gaps in H or relative), tree MIQPs (first tree,
    Re-selection) and whether any topology solve stopped (a search-stopped tree)."""
    if e["kind"] == "dual":
        rec = e["rec"]
        runs = rec["runs"]
        rn, rl = runs["N:every"], runs["L:every"]
        paths = [rn] + ([] if rl.get("shared") else [rl])
        node_all = sum(r["node"]["proved"]+r["node"]["stopped"] for r in paths)
        node_st = sum(r["node"]["stopped"] for r in paths)
        rel = [g for r in paths for g in r["node"].get("stopped_gaps") or [] if g is not None]
        resel = [p.get("reselect") for r in paths for p in r["passes"] if p.get("reselect") is not None]
        first = rec["first"].get("status")
        return dict(node=node_all, node_stopped=node_st, gaps_h=[], gaps_rel=rel, resel=len(resel),
                    resel_stopped=sum(s != 2 for s in resel), first_stopped=int(first not in (2, None)),
                    stopped=bool(node_st or first not in (2, None) or any(s != 2 for s in resel)), h_logged=False)
    log = e["log"]
    node = [x for x in log if x["kind"] == "node" and x["step"] in TOPO]
    tree = [x for x in log if x["kind"] == "tree" and x["step"] in TOPO]
    st = [x for x in node+tree if x["status"] != 2]
    resel = [x for x in tree if x["step"] == "reselect"]
    return dict(node=len(node), node_stopped=sum(x["status"] != 2 for x in node),
                gaps_h=[x["gap"] for x in st if x.get("gap") is not None], gaps_rel=[],
                resel=len(resel), resel_stopped=sum(x["status"] != 2 for x in resel),
                first_stopped=sum(x["status"] != 2 for x in tree if x["step"] == "first_tree"),
                stopped=bool(st), h_logged=True,
                **({} if e.get("node_solves") is None else dict(
                    node_solves=len(e["node_solves"]), node_solves_stopped=sum(s[2] != 2 for s in e["node_solves"]))))


def lookup(reg, e):
    """The full check of e's tree: its own file's when there is one, else an identical tree's on the same data; when
    checks of one tree disagree (time-limited certificate solves), the most wrong certificates and a note."""
    hits = reg.get(rkey(e))
    if not hits:
        return None
    own = [h for h in hits if h[2] == e["file"]]
    if OWN_ONLY[0] and not own:
        return None
    h = max(own or hits, key=lambda h: len(h[0]))
    counts = sorted({len(x[0]) for x in hits})
    note = "" if len(counts) == 1 else f"; checks disagree: {counts} wrong"
    return h[0], h[1]+note, h[2]


def certificates(e, f, x5days, reg):
    """The tree's certificates in three classes: (correct or None, wrong or None, unchecked false lines, status)."""
    lines, false = false_cabinets(f, e["tree"])
    nf = len(false)
    tr = lambda c: None if c is None else int(sum(map(bool, c)))
    if e["kind"] == "dual":
        rec = e["rec"]
        o = (rec.get("outcomes") or {}).get("D")
        if o:
            c = o[1]
            return dict(correct=int(c["certified"]), wrong=int(c["full_wrong"]), unchecked=0, false_cab=nf,
                        status="own full check (end_*.json)", reused=False, mismatch=False)
        d = x5days.get(e["name"])
        if d is None:
            return dict(correct=None, wrong=None, unchecked=nf, false_cab=nf, reused=True, mismatch=False,
                        status="reused, the x5 row not given: unchecked")
        logged = tr(d["certified"])
        lc = (rec.get("logged_certs") or {}).get("certified")
        if full(e["tree"]) != full(d["tree"]):
            why = ("the unmetered-load leaf differs" if on_meters(e["tree"], f.n) == on_meters(d["tree"], f.n) else
                   "the tree differs from the x5 day's on the meters (no certificate source)")
            return dict(correct=None, wrong=None, unchecked=nf, false_cab=nf, reused=True, mismatch=True,
                        unverified=logged, status=f"reused, {why}: needs recomputation")
        out = dict(correct=logged, reused=True, mismatch=False, false_cab=nf,
                   lc_agrees=lc is None or lc == logged)
        hit = lookup(reg, d)
        if nf == 0:
            return dict(out, wrong=0, unchecked=0, status="reused; no false cabinet line")
        if hit is not None:
            return dict(out, wrong=len(hit[0]), unchecked=0, status=f"reused; x5 day's full check ({hit[1]})")
        return dict(out, wrong=None, unchecked=nf, status="reused; the x5 day's full check not given: unchecked")
    out = dict(correct=tr(e["certified"]), false_cab=nf, reused=False, mismatch=False)
    if nf == 0:
        return dict(out, wrong=0, unchecked=0, status="no false cabinet line")
    hit = lookup(reg, e)
    if hit is not None:
        other = "" if hit[2] == e["file"] else "of the identical tree, same data, "
        return dict(out, wrong=len(hit[0]), unchecked=0, status=f"full check {other}({hit[1]})")
    return dict(out, wrong=None, unchecked=nf, status="unchecked", row_wrong=e.get("row_wrong"))


def measures(e, x5days, reg):
    f = case(e["name"])
    T = on_meters(e["tree"], f.n)
    if not laminar(T):
        return None
    behind = sorted({i for rl in f.root_lines() for i in rl})
    right, n = mc.right_paths(T, f)
    rb, nb = mc.right_paths(T, f, behind)
    truth = set(canonical(f.truth()[0]))
    got = set(T)
    m = dict(name=e["name"], group=group(e["name"]), seed=seed(e["name"]), n=n,
             kept=n-mc.mast_metrics(T, f)["mast_distance"], right=right, rb=rb, nb=nb,
             found=sum(tuple(rl) in got for rl in f.root_lines()), cabs=len(f.root_lines()),
             false=len(got-truth), exact=int(got == truth), f1=grouping_f1(T, truth), tree=got,
             minutes=e["seconds"]/60, note=e.get("note"))
    m.update(cert=certificates(e, f, x5days, reg), solve=solver(e))
    if e["kind"] == "dual":
        rec = e["rec"]
        m.update(path=rec["why"]["D"]["path"], end_kept=(rec.get("meas") or {}).get("D", {}).get("kept"),
                 ok_a=rec.get("ok_a"), loop_arm=rec.get("loop_arm"),
                 select_price=(rec.get("loop_rule") or {}).get("select_price", ""),
                 stops=[rec["runs"][p]["stop"] for p in ("N:every", "L:every")],
                 cap=sum(bool(((p.get("log") or {}).get("priced") or {}).get("cap_reached"))
                         for p in rec["runs"]["N:every"]["passes"]+rec["runs"]["L:every"]["passes"]))
    return m


# ------------------------------------------------------------------ tables
def pct(a, b):
    return f"{100*a/b:.1f}" if b else "-"


def sign_p(worse, better):
    k = worse+better
    return sum(math.comb(k, j) for j in range(worse, k+1))/2**k if k else 1.


def tot(ms):
    t = defaultdict(float)
    for m in ms:
        for k in ("kept", "n", "right", "rb", "nb", "found", "cabs", "false", "exact", "f1", "minutes"):
            t[k] += m[k]
        c = m["cert"]
        t["correct"] += c["correct"] or 0
        t["correct_unverified"] += (c["correct"] is None)
        t["wrong"] += c["wrong"] or 0
        t["unchecked"] += c["unchecked"]
        t["unchecked_trees"] += c["unchecked"] > 0 or c["mismatch"]
        t["mismatch"] += c["mismatch"]
        t["false_cab"] += c["false_cab"]
        s = m["solve"]
        t["stopped"] += s["stopped"]
        t["node"] += s["node"]
        t["node_stopped"] += s["node_stopped"]
        t["ns_stopped"] += s.get("node_solves_stopped", s["node_stopped"])    # the rows' node_solves where they exist
        t["cases"] += 1
    return t


def paired(A, R):
    both = sorted(set(A) & set(R))
    b = sum(A[c]["kept"] > R[c]["kept"] for c in both)
    w = sum(A[c]["kept"] < R[c]["kept"] for c in both)
    return b, w, len(both)-b-w, int(sum(A[c]["kept"]-R[c]["kept"] for c in both)), both


def r1(A, R, expected):
    """R1 as registered, the arm A against the reference R (case -> measures)."""
    b, w, e, net, both = paired(A, R)
    ta, tr = tot([A[c] for c in both]), tot([R[c] for c in both])
    n = tr["n"]
    d = lambda k, base: 100*(ta[k]/ta[base]-tr[k]/tr[base]) if ta[base] and tr[base] else 0.
    out = []
    add = lambda nm, ok, s: out.append((nm, "pass" if ok else "FAIL", s))
    add("MAST", net >= -.005*n and w <= b+2, f"{net:+d} of {n:.0f} ({100*net/n:+.2f}%), better {b} / worse {w}")
    add("right paths", d("right", "n") >= -1, f"{d('right', 'n'):+.1f} pt")
    add("behind cabinets", d("rb", "nb") >= -1, f"{d('rb', 'nb'):+.1f} pt")
    add("exact trees", ta["exact"]-tr["exact"] >= -2, f"{ta['exact']-tr['exact']:+.0f}")
    add("false lines", ta["false"]-tr["false"] <= 3, f"{ta['false']-tr['false']:+.0f}")
    add("cabinet lines", ta["found"]-tr["found"] >= -1, f"{ta['found']-tr['found']:+.0f}")
    # certified (correct): unverified certificates count 0 (lower bound) or as logged (upper bound)
    ua = sum((A[c]["cert"].get("unverified") or 0) for c in both if A[c]["cert"]["correct"] is None)
    ur = sum((R[c]["cert"].get("unverified") or 0) for c in both if R[c]["cert"]["correct"] is None)
    lo, hi = ta["correct"]-(tr["correct"]+ur), (ta["correct"]+ua)-tr["correct"]
    s = f"{ta['correct']-tr['correct']:+.0f}" + (f" (unverified: arm {ua}, reference {ur}; range {lo:+.0f} to {hi:+.0f})"
                                                 if ua or ur or ta["correct_unverified"] or tr["correct_unverified"] else "")
    out.append(("certified", "pass" if lo >= -1 else "FAIL" if hi < -1 else "UNDECIDED", s))
    # wrong certificates (full check): unchecked lines all correct (lower) or all wrong (upper)
    wa = (ta["wrong"], ta["wrong"]+ta["unchecked"])
    wr = (tr["wrong"], tr["wrong"]+tr["unchecked"])
    s = f"{wa[0]:.0f} against {wr[0]:.0f}" + (f" (unchecked false cabinet lines: arm {ta['unchecked']:.0f}, reference "
                                              f"{tr['unchecked']:.0f}; trees needing recomputation: "
                                              f"{ta['mismatch']:.0f}, {tr['mismatch']:.0f})"
                                              if ta["unchecked"] or tr["unchecked"] else "")
    out.append(("wrong cert. (full check)", "pass" if wa[1] <= wr[0] else "FAIL" if wa[0] > wr[1] else "UNDECIDED", s))
    add("search-stopped trees", ta["stopped"] <= tr["stopped"]+2, f"{ta['stopped']:.0f} against {tr['stopped']:.0f}")
    add("complete", len(A) == len(R) == expected and set(A) == set(R), f"{len(A)} and {len(R)} of {expected}")
    states = [o[1] for o in out]
    verdict = "fail" if "FAIL" in states else "undecided" if "UNDECIDED" in states else "comparable"
    better = verdict == "comparable" and net > 0 and b > w
    node = (ta["ns_stopped"], tr["ns_stopped"])
    return out, verdict, better, node


def show_point(point, arms, labels, ref, seeds_given):
    M_ = {lab: arms[lab]["meas"].get(point) or {} for lab in labels}
    have = [lab for lab in labels if M_[lab]]
    if not have:
        return
    print(f"\n## {point}\n")
    if point == "5 + 0":
        print("The starts rows' start trees (Algorithm 1 on the 120 passive hours).\n")
    if point == "5 + 1":
        print("DUAL's tree (end_*.json trees.D: the lower plain H of the new-tree and the leader paths through the arm's "
              f"loop), never the x5 row's own day end. **M-set rows: {OLD_M}.**\n")
    notes = sorted({m["note"] for lab in have for m in M_[lab].values() if m.get("note")})
    for x in notes:
        print(f"- note: {x}")
    present = {m["seed"] for lab in have for m in M_[lab].values()}
    groups = [("seed 81", {81}), ("seeds 82-86", set(range(82, 87)))]
    if 81 in present and present-{81}:
        groups.append(("pooled", set(range(0, MAX_SEED+1))))
    for gname, gs in groups:
        sub = {lab: {c: m for c, m in M_[lab].items() if m["seed"] in gs} for lab in have}
        if not any(sub.values()):
            continue
        print(f"### {point}, {gname}\n")
        print("| set | arm | cases | MAST accuracy | net vs " + ref + " | better / worse / equal | p (worse) | right paths "
              "| behind cabinets | exact cabinet lines | exact trees | false lines | F1 (mean) | certified: correct / "
              "wrong / unchecked | search-stopped trees |")
        print("| --- | --- | ---: | --- | ---: | --- | ---: | ---: | ---: | --- | ---: | ---: | ---: | --- | ---: |")
        for sname, sset in (("all", "AM"), ("A", "A"), (OLD_M if point == "5 + 1" else "M", "M")):
            for lab in have:
                ms = {c: m for c, m in sub[lab].items() if m["group"] in sset}
                if not ms:
                    continue
                t = tot(ms.values())
                rs = {c: m for c, m in sub.get(ref, {}).items() if m["group"] in sset}
                if lab == ref or not rs:
                    vs = "- | - | -"
                else:
                    b, w, e, net, _ = paired(ms, rs)
                    vs = f"{net:+d} | {b} / {w} / {e} | {sign_p(w, b):.3f}"
                unc = f"{t['unchecked']:.0f}" + (f" ({t['mismatch']:.0f} need recomp.)" if t["mismatch"] else "")
                cor = f"{t['correct']:.0f}" + (f" (+{t['correct_unverified']:.0f} trees unverified)"
                                               if t["correct_unverified"] else "")
                print(f"| {sname} | {lab} | {t['cases']:.0f} | {pct(t['kept'], t['n'])}% ({t['kept']:.0f}/{t['n']:.0f}) "
                      f"| {vs} | {pct(t['right'], t['n'])}% | {pct(t['rb'], t['nb'])}% | {t['found']:.0f}/{t['cabs']:.0f} "
                      f"| {t['exact']:.0f} | {t['false']:.0f} | {t['f1']/t['cases']:.3f} | {cor} / {t['wrong']:.0f} / {unc} "
                      f"| {t['stopped']:.0f} |")
        print()
        if ref in have and sub.get(ref):
            exp = 16*len(gs & seeds_given)
            reg_note = "the registered verdict" if exp == 96 else \
                f"descriptive ({exp} cases; the registered verdict is on the 96 pooled)"
            print(f"R1 against {ref} at {point}, {gname}: {reg_note}.\n")
            print("| arm | MAST | right paths | behind cabinets | exact trees | false lines | cabinet lines | certified "
                  "| wrong cert. (full check) | search-stopped trees | complete | R1 | better | node MIQPs stopped "
                  "(wgs_report's reading, not registered) |")
            print("| --- |" + " --- |"*13)
            for lab in have:
                if lab == ref or not sub[lab]:
                    continue
                out, verdict, better, node = r1(sub[lab], sub[ref], exp)
                print(f"| {lab} | " + " | ".join(f"{st if st == 'pass' else '**'+st+'**'} ({s})" for _, st, s in out)
                      + f" | **{verdict}** | {'yes' if better else 'no'} | {node[0]:.0f} against {node[1]:.0f} "
                      f"({'within' if node[0] <= node[1]+2 else 'over'} +2) |")
            # proved-only sensitivity (D23)
            print("\nProved-only sensitivity (cases where neither tree's search stopped a solve):\n")
            for lab in have:
                if lab == ref or not sub[lab]:
                    continue
                A_, R_ = sub[lab], sub[ref]
                ok = [c for c in set(A_) & set(R_) if not A_[c]["solve"]["stopped"] and not R_[c]["solve"]["stopped"]]
                b, w, e, net, _ = paired({c: A_[c] for c in ok}, {c: R_[c] for c in ok})
                n = sum(R_[c]["n"] for c in ok)
                print(f"- {lab}: {len(ok)} of {len(set(A_) & set(R_))} pairs; MAST net {net:+d} of {n} "
                      f"({pct(net, n) if n else '-'}%), better {b} / worse {w} / equal {e}")
            print()
    # paired differences and the solver
    if ref in have:
        print(f"### {point}: paired MAST differences against {ref}, and the solves they rest on\n")
        print("Stopped: the tree's search stopped a topology solve (first tree, node, Re-selection or swap MIQP); "
              "the largest stopped gap in H (DUAL: relative node gaps only, its records hold no H gap); "
              ">= m: a stopped gap of at least m = 4.6 H.\n")
        print("| case | n | arm | kept: arm / " + ref + " | difference | cabinet lines: arm / ref | arm stopped (max gap) "
              "| ref stopped (max gap) | rests on a stopped solve |")
        print("| --- | ---: | --- | --- | ---: | --- | --- | --- | --- |")
        R_ = M_[ref]
        rest = Counter()
        for lab in have:
            if lab == ref:
                continue
            for c in sorted(set(M_[lab]) & set(R_), key=lambda c: (seed(c), group(c), c)):
                a, r = M_[lab][c], R_[c]
                if a["kept"] == r["kept"] and a["found"] == r["found"]:
                    continue
                g = lambda m: ("yes" if m["solve"]["stopped"] else "no") + (
                    f" ({max(m['solve']['gaps_h']):.2f} H{', >= m' if max(m['solve']['gaps_h']) >= M else ''})"
                    if m["solve"]["gaps_h"] else f" (rel {max(m['solve']['gaps_rel']):.4f})"
                    if m["solve"]["gaps_rel"] else "")
                on = a["solve"]["stopped"] or r["solve"]["stopped"]
                rest[lab, on] += 1
                print(f"| {short(c)} | {r['n']} | {lab} | {a['kept']} / {r['kept']} | {a['kept']-r['kept']:+d} | "
                      f"{a['found']} / {r['found']} | {g(a)} | {g(r)} | {'yes' if on else 'no (all proved)'} |")
        print()
        for lab in have:
            if lab != ref:
                print(f"- {lab}: {rest[lab, True] + rest[lab, False]} cases differ from {ref}; "
                      f"{rest[lab, True]} rest on a stopped solve, {rest[lab, False]} on proved solves only")
        print()
    print(f"### {point}: solver\n")
    print("| arm | trees | search-stopped trees | first-tree MIQPs stopped | node MIQPs proved / all | stopped node "
          "MIQPs: largest gap / gap >= m | Re-selection MIQPs stopped / all | node_solves stopped (row field) |")
    print("| --- | ---: | ---: | ---: | --- | --- | --- | --- |")
    for lab in have:
        ss = [m["solve"] for m in M_[lab].values()]
        gh = [g for s in ss for g in s["gaps_h"]]
        gr = [g for s in ss for g in s["gaps_rel"]]
        gap = (f"{max(gh):.2f} H / {sum(g >= M for g in gh)}" if gh else
               f"rel {max(gr):.4f} / n.a. (no H gap logged)" if gr else "- / 0")
        ns = (f"{sum(s.get('node_solves_stopped', 0) for s in ss)} of {sum(s.get('node_solves', 0) for s in ss)}"
              if any("node_solves" in s for s in ss) else "-")
        print(f"| {lab} | {len(ss)} | {sum(s['stopped'] for s in ss)} | {sum(s['first_stopped'] for s in ss)} | "
              f"{sum(s['node']-s['node_stopped'] for s in ss)} / {sum(s['node'] for s in ss)} | {gap} | "
              f"{sum(s['resel_stopped'] for s in ss)} / {sum(s['resel'] for s in ss)} | {ns} |")
    print()
    # certificates in detail
    print(f"### {point}: certificates by source\n")
    print("| arm | trees | with false cabinet lines | false cabinet lines | checked by a full check (of them: an identical "
          "tree on the same data in another file) | no false cabinet line | unchecked trees | DUAL reused (x5 day) | "
          "reused, load leaf differs (recompute) |")
    print("| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |")
    for lab in have:
        cs = list(M_[lab].values())
        st = Counter(m["cert"]["status"].split(" (")[0] for m in cs)
        mism = [short(m["name"]) for m in cs if m["cert"]["mismatch"]]
        print(f"| {lab} | {len(cs)} | {sum(m['cert']['false_cab'] > 0 for m in cs)} | "
              f"{sum(m['cert']['false_cab'] for m in cs)} | "
              f"{sum(m['cert']['false_cab'] > 0 and m['cert']['wrong'] is not None for m in cs)} "
              f"({sum('identical tree' in m['cert']['status'] for m in cs)}) | "
              f"{sum(m['cert']['false_cab'] == 0 for m in cs)} | "
              f"{sum(m['cert']['unchecked'] > 0 or m['cert']['mismatch'] for m in cs)} | "
              f"{sum(m['cert']['reused'] for m in cs)} | {len(mism)} {mism if mism else ''} |")
    unc = [(lab, m) for lab in have for m in M_[lab].values() if m["cert"]["unchecked"] or m["cert"]["mismatch"]]
    if unc:
        print("\nUnchecked trees (their false cabinet lines' certificates unknown; the row's restricted check, false "
              "lines over half the meters only, in brackets where logged):\n")
        for lab, m in unc:
            rw = m["cert"].get("row_wrong")
            print(f"- {lab} {short(m['name'])}: {m['cert']['unchecked']} false cabinet line(s); {m['cert']['status']}"
                  + ("" if rw is None else f" [row's restricted wrong: {rw}]"))
    print()
    if point == "5 + 1":
        print("### 5 + 1: DUAL checks\n")
        print("| arm | records | ok_a | loop_arm | select_price | path N / L | my MAST = end file's | runs not stable "
              "| passes with the cap reached | reused certificates: end's logged_certs = x5 day's |")
        print("| --- | ---: | ---: | --- | --- | --- | ---: | ---: | ---: | ---: |")
        for lab in have:
            cs = list(M_[lab].values())
            print(f"| {lab} | {len(cs)} | {sum(bool(m['ok_a']) for m in cs)} | "
                  f"{','.join(sorted({str(m['loop_arm']) for m in cs}))} | "
                  f"{','.join(sorted({repr(m['select_price']) for m in cs}))} | "
                  f"{sum(m['path'] == 'N' for m in cs)} / {sum(m['path'] == 'L' for m in cs)} | "
                  f"{sum(m['end_kept'] == m['kept'] for m in cs)} | "
                  f"{sum(not s.startswith('stable') for m in cs for s in m['stops'])} | {sum(m['cap'] for m in cs)} | "
                  f"{sum(m['cert'].get('lc_agrees', False) for m in cs)} of {sum('lc_agrees' in m['cert'] for m in cs)} |")
        print()


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--arm", nargs="+", action="append", required=True, help="LABEL KEY=FILE[,FILE] ...")
    ap.add_argument("--ref", default=None, help="the reference arm (default: the first --arm)")
    ap.add_argument("--wrong", nargs="*", default=[], help="wrong_cert_check.py logs (chain logs hold them too)")
    ap.add_argument("--seeds", default="81-86")
    ap.add_argument("--own-checks-only", action="store_true",
                    help="no credit from the full check of an identical tree on the same data in another file")
    a = ap.parse_args()
    OWN_ONLY[0] = a.own_checks_only
    seeds = seeds_of(a.seeds)
    if any(s > MAX_SEED for s in seeds):
        raise SystemExit(f"refused: seeds above {MAX_SEED} are confirmation seeds")
    logs = parse_wrong(a.wrong)
    arms, labels = {}, []
    for spec in a.arm:
        lab = spec[0]
        pts, x5days, x5starts, seen, files = load_arm(lab, spec[1:], seeds)
        arms[lab] = dict(pts=pts, x5days=x5days, x5starts=x5starts, seen=seen, files=files)
        labels.append(lab)
    ref = a.ref or labels[0]
    reg, notes = registry(arms, logs)
    for lab in labels:
        A = arms[lab]
        A["meas"] = {}
        for point, cs in A["pts"].items():
            A["meas"][point] = {}
            for c, e in cs.items():
                m = measures(e, A["x5days"], reg)
                if m is None:
                    print(f"- {lab} {point} {short(c)}: crossing tree, left out", file=sys.stderr)
                    continue
                A["meas"][point][c] = m
    seeds_given = {m["seed"] for lab in labels for pt in arms[lab]["meas"].values() for m in pt.values()}
    print(f"# WG against {ref} at 8 + 0, 6 + 0, 5 + 0 and 5 + 1 (seeds {a.seeds}; reference {ref})\n")
    print("Inputs (label: point files); arm names found in the x + 0 rows:\n")
    for lab in labels:
        A = arms[lab]
        fs = "; ".join(f"{k} {', '.join(Path(p).name for p in v)}" for k, v in A["files"].items() if v)
        seen = "; ".join(f"{p}: {','.join(sorted(s))}" for p, s in A["seen"].items())
        cnt = ", ".join(f"{p} {len(A['meas'].get(p) or {})}" for p in POINTS if A["meas"].get(p))
        print(f"- {lab}: {fs} ({cnt}{'; rows hold ' + seen if seen else ''})")
    print(f"- full-check logs: {', '.join(Path(p).name for p in a.wrong) or 'none'}; files covered: "
          f"{', '.join(sorted(logs)) or 'none'}")
    for x in notes:
        print(f"- coverage: {x}")
    print("\nMAST accuracy = 1 - D/n (D the MAST distance, n meters). Certificates: correct = certified true cabinet "
          "lines; wrong = certified false cabinet lines (full check); unchecked = false cabinet lines with no full-check "
          "result (never counted as correct). R1 verdicts: comparable / fail / undecided (unchecked certificates could "
          "decide a criterion); better as registered.")
    for point in POINTS:
        show_point(point, arms, labels, ref, seeds_given)


if __name__ == "__main__":
    main()
