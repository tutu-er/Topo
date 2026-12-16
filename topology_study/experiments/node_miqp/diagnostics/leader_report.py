"""The day-end rules' report from leader_fixed.py's JSON (read only; the user, 2026-12-15). Run from topology_study:
    python -B experiments/node_miqp/diagnostics/leader_report.py OUT.json --first
        the first check (VAL, VAS, VAS-M; phaseP/LEADER_SWAP_CHECK.md)
    python -B experiments/node_miqp/diagnostics/leader_report.py OUT.json [--plot PNG] [--title T] [--full-base N]
        [--rows VAS_DAYS ...] [--xd XD_DAYS ...] [--stop-ref DAYS ...] [--six ROWS ...] [--six-arm ARM]
        [--wrong-logs LOGS ...]   (several OUT.json: their cases pooled; --six-arm may list arms, the first in a row
        counts; --stop-ref's cases where it has them, XD's elsewhere)
        the 2 x 2 (rules A-D against VAS and VAS-M): the rules' table, paired comparisons, every affected case with its
        candidates and the lines that differ, the margin sweep (a plot with --plot), and with --xd the registered
        reading against XD at 5 + 1 (phase O's "comparable"), each rule's 5 + 1 against its own 6 + 0 (--six rows,
        --six-arm: VAS's arm in them, VA in phase O's) and search-stopped trees against --stop-ref (O4: VA2).
Wrong certificates (full check): --full-base is the full check's count over VAS's logged day trees (wrong_cert_check;
O4: 0 at 5 + 1). A rule's count = that, less the full check of VAS's tree, plus the full check of the rule's tree, in
every affected case (leader_fixed.py --certs). Without --full-base, --wrong-logs gives it from the check's output."""
import argparse
import json
import math
import re
from collections import defaultdict
from pathlib import Path

RULES = ("A", "B", "C", "D", "VAS", "VAS-M")
NAMES = {"A": "A (VAL)", "B": "B (VAL-0)", "C": "C", "D": "D", "VAS": "VAS", "VAS-M": "VAS-M"}
FAMILIES = {"{T_L, T_N}": ("L", "N"), "{T_L, T_N, T_R}": ("L", "N", "R")}
CAND = {"L0": "L0", "L": "T_L", "N": "T_N", "R": "T_R"}
CASES = {}


def short(c):
    p = c.split("_")
    return f"{p[3]}_{p[4]} {p[6]}"


def seed_of(c):
    return int(c.rsplit("_s", 1)[1])


def case(name):
    if name not in CASES:
        from ptid.runs import main_cases as mc
        _, _, _, layout, draw, _, seed = name.split("_")
        CASES[name] = mc.make_main(layout, int(seed[1:]), int(draw), "dev")
    return CASES[name]


def sign_p(k, n):
    return sum(math.comb(n, i) for i in range(k, n+1))/2**n if n else 1.


def choose(H, cands, margin, ref="L"):
    best = min(cands, key=lambda k: (H[k], k != ref))
    return best if H[ref]-H[best] > margin else ref


# ------------------------------------------------------------------ the first check (LEADER_SWAP_CHECK.md)
def first(R):
    RL = ("VAL", "VAS", "VAS-M")
    bad = {c: (r["err_new"], r["err_prev"]) for c, r in R.items() if r["err_new"] > 0.01 or r["err_prev"] > 0.01
           or not r["logged_final_ok"]}
    ms = sorted({r["m"] for r in R.values()})
    print("# The previous leader's root swap on fixed day data: VAL, VAS and VAS-M (48 VAS day ends, seeds 81-83, "
          "5 + 1)\n")
    print(f"Rebuilt day data: the new tree's and the refined leader's H match the logged values (within 0.01) and "
          f"VAS's final tree is the logged one in {len(R)-len(bad)} of {len(R)} cases" + (f"; not in {bad}" if bad
                                                                                         else "") +
          f". m = {ms}; the leader's polish margin {sorted({r['prev_polish'] for r in R.values()})}.\n")
    ch = [c for c in R if R[c]["changed"]]
    print(f"The root swap changed the previous leader in {len(ch)} of {len(R)} cases.\n")
    print("| case | H original leader | H swapped leader | fall in H | reaches m? | H new tree | new tree beats "
          "original by | swapped = new tree? | VAL's polish moves |")
    print("| --- | ---: | ---: | ---: | --- | ---: | ---: | --- | ---: |")
    for c in ch:
        r = R[c]
        print(f"| {short(c)} | {r['h_orig']:.3f} | {r['h_swapped']:.3f} | {r['fall']:.3f} | "
              f"{'yes' if r['fall'] >= r['m'] else 'no'} | {r['h_new']:.3f} | {r['h_orig']-r['h_new']:.3f} | "
              f"{'yes' if r['swapped_is_new'] else 'no'} | {r['polish_val']} |")
    print("\nThe day's final tree in these cases (MAST: meters kept of all; cabinet lines exact of the case's):\n")
    print("| case | VAL: MAST | VAL: cabinet lines | VAL: false lines | VAS: MAST | VAS: cabinet lines | VAS: false "
          "lines | VAS-M: MAST | VAS-M: cabinet lines | VAS-M: false lines |")
    print("| --- | --- | --- | ---: | --- | --- | ---: | --- | --- | ---: |")
    for c in ch:
        row = [short(c)]
        for k in RL:
            m = R[c]["meas"][k]
            row += [f"{m['kept']} / {m['n']}", f"{m['cabs']} of {m['ncab']}", str(m["false"])]
        print("| " + " | ".join(row) + " |")
    print(f"\nAll {len(R)} cases (only the {len(ch)} above differ between the rules):\n")
    print("| rule | MAST % (kept / meters) | right paths % | behind cabinets % | cabinet lines exact | false lines | "
          "exact trees |")
    print("| --- | --- | ---: | ---: | --- | ---: | ---: |")
    for k in RL:
        t = {x: sum(R[c]["meas"][k][x] for c in R) for x in ("kept", "n", "right", "rb", "nb", "cabs", "ncab",
                                                               "false", "exact")}
        print(f"| {k} | {100*t['kept']/t['n']:.2f} ({t['kept']} / {t['n']}) | {100*t['right']/t['n']:.1f} | "
              f"{100*t['rb']/t['nb']:.1f} | {t['cabs']} of {t['ncab']} | {t['false']} | {t['exact']} |")


# ------------------------------------------------------------------ the 2 x 2
def certs_of(r, k):
    """(certified true cabinet lines, wrong (rows), wrong (full check) or None) of candidate k in case r."""
    if r.get("outcomes") and k in r["outcomes"]:
        s = r["outcomes"][k][1]
        return s["certified"], s["wrong"], s["full_wrong"]
    if k not in r["same"][r["final"]["VAS"]]:            # not certified here, and not VAS's logged tree
        return None, None, None
    lc = r.get("logged_certs") or {}
    return lc.get("certified"), lc.get("wrong"), None


def tally(R, pick, full_base):
    """Pooled measures of the trees picked (pick(case record) -> candidate)."""
    t = defaultdict(float)
    full = full_base
    for c, r in R.items():
        k = pick(r)
        m = r["meas"][k]
        for x in ("kept", "n", "right", "rb", "nb", "cabs", "ncab", "true", "false", "exact"):
            t[x] += m[x]
        cert, wrong, fw = certs_of(r, k)
        t["cert"] += cert or 0
        t["wrong"] += wrong or 0
        if r["affected"] and full is not None:
            fv = certs_of(r, r["final"]["VAS"])[2]
            full = None if fw is None or fv is None else full-fv+fw
    t["full"] = full
    return t


def row_of(name, t):
    full = "-" if t["full"] is None else int(t["full"])
    return (f"| {name} | {100*t['kept']/t['n']:.2f} ({int(t['kept'])} / {int(t['n'])}) | {int(t['exact'])} | "
            f"{100*t['right']/t['n']:.1f} | {100*t['rb']/t['nb']:.1f} | {int(t['cabs'])} of {int(t['ncab'])} | "
            f"{int(t['false'])} | {int(t['cert'])} | {int(t['wrong'])} | {full} |")


HEAD = ("| rule | MAST % (kept / meters) | exact trees | right paths % | behind cabinets % | cabinet lines exact | "
        "false lines | certified cabinet lines | wrong cert. (rows) | wrong cert. (full) |\n"
        "| --- | --- | ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: |")


def paths(tree, f):
    """{meter: whether its set of lines is the true one}."""
    true = [tuple(C) for C in f.truth()[0]]
    T = [tuple(C) for C in tree]
    return {i: {C for C in T if i in C} == {C for C in true if i in C} for i in range(f.n)}


def structure(c, r, a, b):
    """The lines of tree a (the leader) and b (the lower tree) that differ, and the meters whose path changes."""
    f = case(c)
    true = {tuple(C) for C in f.truth()[0]}
    cabs = {tuple(rl) for rl in f.root_lines()}
    ta, tb = [tuple(i for i in C if i < f.n) for C in r["trees"][a]], [tuple(i for i in C if i < f.n)
                                                                         for C in r["trees"][b]]
    A, B = {C for C in ta if C}, {C for C in tb if C}
    tag = lambda C: f"{len(C)} meters ({C[0]}-{C[-1]}), {'true' if C in true else 'false'}" + \
        (", a true cabinet line" if C in cabs else "")
    pa, pb = paths(sorted(A), f), paths(sorted(B), f)
    better = sorted(i for i in pa if pb[i] and not pa[i])
    worse = sorted(i for i in pa if pa[i] and not pb[i])
    return ([tag(tuple(sorted(C))) for C in sorted(A-B, key=len, reverse=True)],
            [tag(tuple(sorted(C))) for C in sorted(B-A, key=len, reverse=True)], better, worse)


def sweep(R, full_base):
    """Each family's pooled measures on every interval of the margin between the observed falls in (0, m]: on
    [b_i, b_i+1) a case switches when its fall exceeds the margin, so it is evaluated at the interval's midpoint (the
    rounding of H cannot move a fall across it)."""
    m = max(r["m"] for r in R.values())
    pts = sorted({0.} | {b for r in R.values() for b in r["breakpoints"] if b < m})
    ivs = [(lo, hi) for lo, hi in zip(pts, pts[1:]+[m])]
    out = {}
    for fam, cands in FAMILIES.items():
        out[fam] = [((lo, hi), tally(R, lambda r, cands=cands, mu=(lo+hi)/2: choose(r["H"], cands, mu), full_base))
                    for lo, hi in ivs]
    return ivs, out


def differs(r):
    """Whether the rules, or a margin in [0, m], pick different trees in case r."""
    m = r["m"]
    picks = set(r["final"].values()) | {choose(r["H"], c, mu) for c in FAMILIES.values() for mu in (0., m)}
    return len({min(r["same"][k]) for k in picks}) > 1


def plot(path, title, sw):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    ivs, out = sw
    panels = [("MAST accuracy (%)", lambda t: 100*t["kept"]/t["n"]),
              ("right paths (%)", lambda t: 100*t["right"]/t["n"]),
              ("cabinet lines exact", lambda t: t["cabs"]),
              ("false lines", lambda t: t["false"]),
              ("wrong certificates (full check)", lambda t: t["full"] if t["full"] is not None else float("nan"))]
    colors = {"{T_L, T_N}": "#2a6fdb", "{T_L, T_N, T_R}": "#d9822b"}
    styles = {"{T_L, T_N}": "-", "{T_L, T_N, T_R}": "--"}
    fig, axes = plt.subplots(1, len(panels), figsize=(3.2*len(panels), 3.0), constrained_layout=True)
    m = ivs[-1][1]
    for ax, (name, fn) in zip(axes, panels):
        for fam, vals in out.items():
            xs = [lo for (lo, _), _ in vals]+[m]
            ys = [fn(t) for _, t in vals]
            ax.step(xs, ys+[ys[-1]], where="post", color=colors[fam], linestyle=styles[fam], linewidth=2,
                    label=fam)
        for b in [lo for lo, _ in ivs[1:]]:
            ax.axvline(b, color="#bbbbbb", linewidth=0.6, zorder=0)
        ax.set_title(name, fontsize=9)
        ax.set_xlabel("day-end margin (H units; m = 4.6)", fontsize=8)
        ax.tick_params(labelsize=8)
        ax.spines[["top", "right"]].set_visible(False)
        lo, hi = ax.get_ylim()
        if hi-lo < 1:
            mid = (hi+lo)/2
            ax.set_ylim(mid-0.5, mid+0.5)
    axes[0].legend(fontsize=7, frameon=False, title="candidates", title_fontsize=7)
    fig.suptitle(title + " (a switch needs a fall in H above the margin; grey: the observed falls)", fontsize=9)
    fig.savefig(path, dpi=150)


def rows_of(paths_):
    out = {}
    for p in paths_ or ():
        for line in open(p, encoding="utf-8"):
            if line.strip():
                r = json.loads(line)
                out[r["feeder"]["name"] if isinstance(r["feeder"], dict) else r["feeder"]] = r
    return out


TOPO = ("first_tree", "generation", "reselect", "swap", "pair_swap", "root_swap")


def stopped(day):
    log = day.get("solve_log") or (day.get("end_trace") or {}).get("solve_log") or []
    return any(e["status"] == 9 and e["step"] in TOPO and e["kind"] in ("tree", "node") for e in log)


def parse_wrong(paths_):
    """{(file, side): (trees, false, wrong)} from wrong_cert_check's outputs."""
    out = {}
    for p in paths_ or ():
        for block in open(p, encoding="utf-8").read().split("== ")[1:]:
            fn = Path(block.split(":", 1)[0]).name
            for line in block.splitlines():
                mm = re.match(r"\| ([^|]+) \| (\d+) \| (\d+) \| (\d+) \|", line)
                if mm and mm.group(1).strip() not in ("arm / side", "---"):
                    out[(fn, mm.group(1).strip())] = tuple(int(mm.group(i)) for i in (2, 3, 4))
    return out


def day_meas(c, day):
    from ptid.runs import main_cases as mc
    f = case(c)
    T = [tuple(C) for C in day["tree"]]
    true = {tuple(C) for C in f.truth()[0]}
    behind = sorted({i for rl in f.root_lines() for i in rl})
    right, n = mc.right_paths(T, f)
    rb, nb = mc.right_paths(T, f, behind)
    return dict(n=n, kept=n-mc.mast_metrics(T, f)["mast_distance"], right=right, rb=rb, nb=nb,
                cabs=sum(day["found"]), ncab=len(day["found"]), false=len({*T}-true), exact=int({*T} == true),
                cert=sum(day["certified"]), wrong=day.get("wrong") or 0, stopped=stopped(day))


def against_xd(R, a, full_base):
    """Phase O's reading at 5 + 1 for every rule against XD's own day (and search-stopped against --stop-ref)."""
    XD = {c: day_meas(c, r["splits"]["1"]["days"][0]) for c, r in rows_of(a.xd).items() if c in R}
    VASR = rows_of(a.rows)
    SR = {c: day_meas(c, r["splits"]["1"]["days"][0]) for c, r in rows_of(a.stop_ref).items() if c in R}
    six = {}
    for c, r in rows_of(a.six).items():
        if c in R:
            arms = r.get("arms", {})
            own = next((k for k in a.six_arm.split(",") if k in arms), None)     # VAS's 6 + 0 arm in these rows
            six[c] = {k: arms[k0] for k, k0 in (("XD", "XD"), ("own", own)) if k0 in arms}
    W = parse_wrong(a.wrong_logs)
    xd_full = None
    for (fn, side), v in W.items():
        if side == "day 1" and any(Path(p).name == fn for p in a.xd):
            xd_full = (xd_full or 0)+v[2]
    def kept6(c, arm):
        from ptid.runs import main_cases as mc
        if c not in six or arm not in six[c]:
            return None
        return case(c).n-mc.mast_metrics([tuple(C) for C in six[c][arm]["tree"]], case(c))["mast_distance"]

    xw6 = sum(1 for c in XD if kept6(c, "XD") is not None and XD[c]["kept"] < kept6(c, "XD"))
    print("\n## Against XD at 5 + 1 (phase O's reading; XD's own day from its own start)\n")
    print(f"XD: {len(XD)} cases; its 5 + 1 worse than its own 6 + 0 in {xw6}. Wrong certificates (full check) of XD's "
          f"day trees: {xd_full if xd_full is not None else 'not given'}.\n")
    for rule in RULES:
        both = [c for c in R if c in XD]
        mine = {c: R[c]["meas"][R[c]["final"][rule]] for c in both}
        w = sum(mine[c]["kept"] > XD[c]["kept"] for c in both)
        l = sum(mine[c]["kept"] < XD[c]["kept"] for c in both)
        net = sum(mine[c]["kept"]-XD[c]["kept"] for c in both)
        n = sum(XD[c]["n"] for c in both)
        S = lambda d, k: sum(d[c][k] for c in both)
        t = tally({c: R[c] for c in both}, lambda r: r["final"][rule], full_base)
        st_mine = sum(stopped(VASR[c]["splits"]["1"]["days"][0]) for c in both if c in VASR)
        st_x = sum(XD[c]["stopped"] for c in both)        # the reference: --stop-ref's case where given, else XD's
        st_r = sum((SR[c] if c in SR else XD[c])["stopped"] for c in both) if SR else None
        own_w = sum(1 for c in both if kept6(c, "own") is not None and mine[c]["kept"] < kept6(c, "own"))
        own_b = sum(1 for c in both if kept6(c, "own") is not None and mine[c]["kept"] > kept6(c, "own"))
        crit = [("MAST", net >= -0.005*n and l <= w+2, f"{net:+d} of {n}, better {w} / worse {l}"),
                ("right paths", 100*t["right"]/t["n"] >= 100*S(XD, "right")/S(XD, "n")-1.0,
                 f"{100*(t['right']/t['n']-S(XD, 'right')/S(XD, 'n')):+.1f} pt"),
                ("behind cabinets", 100*t["rb"]/t["nb"] >= 100*S(XD, "rb")/S(XD, "nb")-1.0,
                 f"{100*(t['rb']/t['nb']-S(XD, 'rb')/S(XD, 'nb')):+.1f} pt"),
                ("exact trees", t["exact"] >= S(XD, "exact")-2, f"{int(t['exact']-S(XD, 'exact')):+d}"),
                ("false lines", t["false"] <= S(XD, "false")+3, f"{int(t['false']-S(XD, 'false')):+d}"),
                ("cabinet lines", t["cabs"] >= S(XD, "cabs")-1, f"{int(t['cabs']-S(XD, 'cabs')):+d}"),
                ("certified", t["cert"] >= S(XD, "cert")-1, f"{int(t['cert']-S(XD, 'cert')):+d}")]
        if t["full"] is not None and xd_full is not None:
            crit.append(("wrong cert. (full)", t["full"] <= xd_full, f"{int(t['full'])} against {xd_full}"))
        else:
            crit.append(("wrong cert. (rows)", t["wrong"] <= S(XD, "wrong"), f"{int(t['wrong'])} against "
                         f"{int(S(XD, 'wrong'))}"))
        ref, sname = (st_r, "the same-load reference" + (", else XD" if len(SR) < len(both) else "")) \
            if st_r is not None else (st_x, "XD")
        crit.append((f"search-stopped (vs {sname})", st_mine <= ref+2, f"{st_mine} against {ref}; XD {st_x}"))
        crit.append(("complete", len(both) == len(R) == 16*len({seed_of(c) for c in R}), f"{len(both)} of {len(R)}"))
        crit.append(("5 + 1 vs own 6 + 0", own_w <= xw6+2, f"worse {own_w} (better {own_b}) against XD's {xw6}"))
        ok = all(p for _, p, _ in crit)
        print(f"**{NAMES[rule]} against XD:** {'COMPARABLE' if ok else 'not comparable'}\n")
        print("| criterion | result |\n| --- | --- |")
        for cname, p, det in crit:
            print(f"| {cname} | {'pass' if p else '**FAIL**'} ({det}) |")
        print()


def two_by_two(R, a):
    m = max(r["m"] for r in R.values())
    full_base = a.full_base
    if full_base is None and a.wrong_logs and a.rows:
        W = parse_wrong(a.wrong_logs)
        vals = [v[2] for (fn, side), v in W.items() if side == "day 1" and any(Path(p).name == fn for p in a.rows)]
        full_base = sum(vals) if vals else None
    bad = [short(c) for c, r in R.items() if r["err_new"] > 0.01 or r["err_prev"] > 0.01 or not r["logged_final_ok"]]
    aff = [c for c in R if differs(R[c])]
    above = [c for c in R if c not in aff and R[c]["H"]["L"]-min(R[c]["H"][k] for k in "NR") > R[c]["m"]]
    seeds = sorted({seed_of(c) for c in R})
    print(f"# {a.title}: the day-end rule on fixed day data ({len(R)} VAS day ends, seeds "
          f"{seeds[0]}-{seeds[-1]}, 5 + 1)\n")
    print(f"- Rebuild: the logged H of the new tree and of VAS's refined leader reproduced within 0.01 and VAS's tree "
          f"the logged one in {len(R)-len(bad)} of {len(R)}" + (f" (not in {', '.join(bad)})" if bad else "") +
          f". m = {m}.")
    print(f"- T_L differs from the entering leader (the polish at m moved a meter) in "
          f"{sum(r['polish_L'] > 0 for r in R.values())} of {len(R)}.")
    print(f"- The leader's root swap changed it in {sum(r['changed'] for r in R.values())} of {len(R)}; its node MIQP "
          f"ended proved (status 2) in {sum(r['root_swap']['status'] == 2 for r in R.values())} of {len(R)}, "
          f"{sum(r['root_swap']['node_seconds'] for r in R.values())/60:.0f} minutes in all (A and B do not run it).")
    print(f"- Affected cases (the rules, or a margin in [0, m], pick different trees): {len(aff)}: "
          f"{', '.join(short(c) for c in aff)}. Every rule switches to the lower tree (a fall above m) in "
          f"{len(above)}: {', '.join(short(c) for c in above) or 'none'}.")
    print(f"- Wrong certificates (full check) of VAS's logged day trees: "
          f"{full_base if full_base is not None else 'not given'}; the rules' counts below differ only by the "
          f"affected cases' candidates, each certified here.")
    same = lambda x, y: sum(same_one(R[c], x, y) for c in R)
    print("\n## The predictions (recorded before any result)\n")
    print(f"1. A = VAL = VAS-M = C: A = VAL in {sum(R[c]['final']['A'] == R[c]['final']['VAL'] for c in R)}, A = VAS-M "
          f"in {same('A', 'VAS-M')}, A = C in {same('A', 'C')} of {len(R)} (the same tree).")
    print(f"2. B = D: {same('B', 'D')} of {len(R)}.")
    print(f"3. B differs from A in: {', '.join(short(c) for c in R if not same_one(R[c], 'A', 'B'))}.")
    print(f"4. B against VAS, the same tree in: {', '.join(short(c) for c in aff if same_one(R[c], 'B', 'VAS'))}; a "
          f"different tree in: {', '.join(short(c) for c in aff if not same_one(R[c], 'B', 'VAS'))}.")
    print(f"\n## 1. The rules on all {len(R)} cases\n")
    print(HEAD)
    T = {}
    for rule in RULES:
        T[rule] = tally(R, lambda r, rule=rule: r["final"][rule], full_base)
        print(row_of(NAMES[rule], T[rule]))
    print("\n## 2. Paired comparisons (case by case; MAST: meters kept)\n")
    print("| comparison | better / worse / equal | p (sign test) | net meters | cabinet lines | false lines | exact trees "
          "| certified | wrong (full) |")
    print("| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |")
    for x, y, what in (("B", "A", "the day-end margin"), ("C", "A", "the root swap at m"),
                       ("D", "B", "the root swap at 0"), ("B", "VAS", "the consistent rule against VAS"),
                       ("A", "VAS", "VAL against VAS")):
        kx = {c: R[c]["meas"][R[c]["final"][x]]["kept"] for c in R}
        ky = {c: R[c]["meas"][R[c]["final"][y]]["kept"] for c in R}
        w, l = sum(kx[c] > ky[c] for c in R), sum(kx[c] < ky[c] for c in R)
        fx, fy = T[x]["full"], T[y]["full"]
        print(f"| {NAMES[x]} against {NAMES[y]} ({what}) | {w} / {l} / {len(R)-w-l} | "
              f"{sign_p(max(w, l), w+l):.2f} | {int(T[x]['kept']-T[y]['kept']):+d} | {int(T[x]['cabs']-T[y]['cabs']):+d}"
              f" | {int(T[x]['false']-T[y]['false']):+d} | {int(T[x]['exact']-T[y]['exact']):+d} | "
              f"{int(T[x]['cert']-T[y]['cert']):+d} | {'-' if fx is None or fy is None else f'{int(fx-fy):+d}'} |")
    print("\n## 3. Every affected case\n")
    print("| case | H T_L | T_L - T_N | T_L - T_R | L0 - T_R | picks A / B / C / D / VAS / VAS-M |")
    print("| --- | ---: | ---: | ---: | ---: | --- |")
    for c in aff:
        r, H = R[c], R[c]["H"]
        print(f"| {short(c)} | {H['L']:.3f} | {H['L']-H['N']:.3f} | {H['L']-H['R']:.3f} | {H['L0']-H['R']:.3f} | "
              f"{' / '.join(CAND[r['final'][k]] for k in RULES)} |")
    print("\nEach candidate (T_R = T_N or T_R = T_L marked; MAST: meters kept / all; certificates: certified true "
          "cabinet lines, wrong in the rows' test, wrong in the full check):\n")
    print("| case | candidate | H | MAST | right paths | cabinet lines exact | true / false lines | certified | wrong "
          "(rows) | wrong (full) |")
    print("| --- | --- | ---: | --- | --- | --- | --- | ---: | ---: | ---: |")
    for c in aff:
        r = R[c]
        shown = set()
        for k in ("L", "N", "R"):
            dup = [j for j in r["same"][k] if j in ("L", "N", "R") and j != k]
            if any(j in shown for j in dup):
                continue
            shown.add(k)
            mm = r["meas"].get(k)
            if mm is None:
                continue
            ce, wr, fw = certs_of(r, k)
            print(f"| {short(c)} | {' = '.join(CAND[j] for j in [k, *dup])} | {r['H'][k]:.3f} | {mm['kept']} / "
                  f"{mm['n']} | {mm['right']} / {mm['n']} | {mm['cabs']} of {mm['ncab']} | {mm['true']} / "
                  f"{mm['false']} | {ce} | {wr} | {'-' if fw is None else fw} |")
    print("\n## 4. What differs between the leader and the lower tree (the tree B or D picks)\n")
    for c in aff:
        r = R[c]
        low = r["final"]["D"] if r["final"]["D"] != "L" else r["final"]["B"]
        if low == "L":
            continue
        only_l, only_b, better, worse = structure(c, r, "L", low)
        ml, mb = r["meas"]["L"], r["meas"][low]
        print(f"- **{short(c)}** (T_L to {CAND[low]}, H {r['H']['L']-r['H'][low]:.3f} lower; MAST {ml['kept']} to "
              f"{mb['kept']} of {ml['n']}; cabinet lines {ml['cabs']} to {mb['cabs']}; false lines {ml['false']} to "
              f"{mb['false']}):")
        print(f"  - only in T_L: {'; '.join(only_l) or 'none'}")
        print(f"  - only in {CAND[low]}: {'; '.join(only_b) or 'none'}")
        print(f"  - meters whose path becomes right: {better or 'none'}; becomes wrong: {worse or 'none'}")
    ivs, out = sw = sweep(R, full_base)
    print("\n## 5. The margin sweep (a case switches when its fall exceeds the margin)\n")
    print("| candidates | margin | MAST % | right paths % | cabinet lines | false lines | wrong cert. (full) |")
    print("| --- | --- | ---: | ---: | ---: | ---: | ---: |")
    for fam, vals in out.items():
        for (lo, hi), t in vals:
            iv = f"[{lo:.3f}, {hi:.3f})" if hi < ivs[-1][1] else f"[{lo:.3f}, {hi:.3f}]"
            print(f"| {fam} | {iv} | {100*t['kept']/t['n']:.2f} | {100*t['right']/t['n']:.1f} | {int(t['cabs'])} | "
                  f"{int(t['false'])} | {'-' if t['full'] is None else int(t['full'])} |")
    if a.plot:
        plot(a.plot, a.title, sw)
        print(f"\nPlot: {Path(a.plot).name}")
    if a.xd:
        against_xd(R, a, full_base)


def same_one(r, x, y):
    return r["final"][x] in r["same"][r["final"][y]]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("json", nargs="+")        # several: their cases pooled (e.g. seeds 81-83 and 84-86)
    ap.add_argument("--first", action="store_true")
    ap.add_argument("--plot")
    ap.add_argument("--title", default="Phase P")
    ap.add_argument("--full-base", type=int)
    ap.add_argument("--rows", nargs="*")
    ap.add_argument("--xd", nargs="*")
    ap.add_argument("--stop-ref", nargs="*")
    ap.add_argument("--six", nargs="*")
    ap.add_argument("--six-arm", default="VAS")
    ap.add_argument("--wrong-logs", nargs="*")
    a = ap.parse_args()
    R = {}
    for p in a.json:
        part = json.load(open(p))
        assert not set(part) & set(R), f"a case twice: {sorted(set(part) & set(R))[:3]}"
        R.update(part)
    first(R) if a.first else two_by_two(R, a)


if __name__ == "__main__":
    main()
