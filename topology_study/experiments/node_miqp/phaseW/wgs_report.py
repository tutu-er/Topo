"""WG and WS against OPT at one x + 0 point (EXPERIMENTS.md, "WG and WS: OPT's node price moved from line generation to
Re-selection", registered c857b2e). Paired case by case against OPT, OPT-W0 beside: MAST first, then exact cabinet
lines, right paths (all meters; behind cabinets), false lines, exact trees, certificates, minutes and the solver check
(node MIQPs stopped; Re-selection MIQPs stopped); R1's criteria against OPT; then the registered mechanism readouts from
the rows' priced records (discovery, suppression, order, convergence). Run from a topology_study at ea6c5b7 or later:
    python -B wgs_report.py --point 8+0 OPT=ROWS OPTW0=ROWS WG=ROWS WS=ROWS > report.md
The first label is the reference (OPT); every row file holds one arm per row."""
import argparse
import json
from collections import defaultdict
from math import comb

from ptid.method.sets import canonical, laminar
from ptid.runs import main_cases as mc

ap = argparse.ArgumentParser()
ap.add_argument("--point", default="")
ap.add_argument("arms", nargs="+", help="LABEL=ROWS, the reference first")
A = ap.parse_args()
labels, rows = [], defaultdict(dict)
for spec in A.arms:
    label, _, path = spec.partition("=")
    labels.append(label)
    for line in open(path, encoding="utf-8"):
        if line.strip():
            r = json.loads(line)
            (arm, x), = r["arms"].items()
            rows[r["feeder"]["name"]][label] = (r["feeder"], arm, x)
ref = labels[0]
cases = sorted((n for n in rows if all(l in rows[n] for l in labels)), key=lambda s: (s.split("_")[-1], s))
short = lambda n: n.replace("main_edp_dev_", "")
CASE = {}


def case_of(feeder):
    if feeder["name"] not in CASE:
        CASE[feeder["name"]] = mc.case_of(feeder)
    return CASE[feeder["name"]]


def measures(feeder, x):
    f = case_of(feeder)
    T = [tuple(C) for C in x["tree"]]
    if not laminar(T):
        return None
    behind = sorted({i for rl in f.root_lines() for i in rl})
    right, n = mc.right_paths(T, f)
    rb, nb = mc.right_paths(T, f, behind)
    truth = set(canonical(f.truth()[0]))
    got = set(canonical(T))
    cert = x.get("certified")
    node = x.get("node_solves", [])
    passes = x.get("passes", [])
    priced = [((p.get("log") or {}).get("priced") or {}) for p in passes]
    resel_stopped = sum(1 for p in passes if (p.get("log") or {}).get("reselect") == 9)
    return dict(kept=n-mc.mast_metrics(T, f)["mast_distance"], n=n, right=right, rb=rb, nb=nb,
                found=sum(tuple(rl) in got for rl in f.root_lines()), cabs=len(f.root_lines()),
                false=len(got-truth), true_got=got & truth, false_got=got-truth, exact=int(got == truth),
                cert=None if cert is None else sum(cert), minutes=x.get("seconds", 0)/60,
                stop=x.get("stop", ""), passes=len(passes), node=len(node), node_stopped=sum(1 for s in node if s[2] == 9),
                resel_stopped=resel_stopped, priced=priced, tree=got)


M = {n: {l: measures(rows[n][l][0], rows[n][l][2]) for l in labels} for n in cases}
print(f"# WG and WS against OPT at {A.point} ({len(cases)} cases; reference {ref})\n")
print("Per case: MAST kept / meters, cabinet lines found / all, false lines, exact tree (E), certified lines (c); "
      "** marks a difference from the reference in MAST, cabinet lines or false lines.\n")
print("| case | " + " | ".join(labels) + " |")
print("| --- |" + " --- |"*len(labels))
for n in cases:
    r = M[n][ref]
    cells = []
    for l in labels:
        m = M[n][l]
        if m is None:
            cells.append("crossing")
            continue
        d = l != ref and r is not None and (m["kept"], m["found"], m["false"]) != (r["kept"], r["found"], r["false"])
        cells.append(("**" if d else "") + f"{m['kept']}/{m['n']}, cab {m['found']}/{m['cabs']}, x{m['false']}"
                     + (" E" if m["exact"] else "") + ("" if m["cert"] is None else f" c{m['cert']}")
                     + f", {m['minutes']:.0f}m, s{m['node_stopped']}" + ("**" if d else ""))
    print(f"| {short(n)} | " + " | ".join(cells) + " |")

tot = {l: defaultdict(float) for l in labels}
for n in cases:
    for l in labels:
        m = M[n][l]
        if m is None:
            continue
        for k in ("kept", "n", "right", "rb", "nb", "found", "cabs", "false", "exact", "minutes", "node", "node_stopped",
                  "resel_stopped", "passes"):
            tot[l][k] += m[k]
        tot[l]["cert"] += m["cert"] or 0
        tot[l]["cases"] += 1
print("\n| arm | MAST accuracy | cabinet lines | right path | behind cabinets | false lines | exact trees | certified "
      "| mean minutes | node MIQPs proved / all | Re-selections stopped | passes |")
print("| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |")
for l in labels:
    t = tot[l]
    print(f"| {l} | {100*t['kept']/t['n']:.1f}% ({t['kept']:.0f}) | {t['found']:.0f}/{t['cabs']:.0f} | "
          f"{100*t['right']/t['n']:.1f}% | {100*t['rb']/max(t['nb'], 1):.1f}% | {t['false']:.0f} | {t['exact']:.0f} | "
          f"{t['cert']:.0f} | {t['minutes']/t['cases']:.0f} | {t['node']-t['node_stopped']:.0f}/{t['node']:.0f} | "
          f"{t['resel_stopped']:.0f} | {t['passes']:.0f} |")

sign_p = lambda w, l: sum(comb(w+l, k) for k in range(w, w+l+1))/2**(w+l) if w+l else 1.
print(f"\nR1 against {ref} (MAST net >= -0.5% with worse <= better + 2; right paths and behind cabinets >= -1 pt; exact "
      "trees >= -2; false lines <= +3; cabinet lines >= -1; certified >= -1; node MIQPs stopped <= +2):\n")
print("| arm | better / worse / equal (MAST) | net meters | p (one-sided, worse) | MAST | right | behind | exact | false "
      "| cabinet | certified | stopped | R1 |")
print("| --- | --- | ---: | ---: | --- | --- | --- | --- | --- | --- | --- | --- | --- |")
r0 = tot[ref]
for l in labels[1:]:
    t = tot[l]
    b = sum(1 for n in cases if M[n][l] and M[n][ref] and M[n][l]["kept"] > M[n][ref]["kept"])
    w = sum(1 for n in cases if M[n][l] and M[n][ref] and M[n][l]["kept"] < M[n][ref]["kept"])
    net = t["kept"]-r0["kept"]
    chk = dict(MAST=net/r0["n"] >= -.005 and w <= b+2,
               right=100*(t["right"]/t["n"]-r0["right"]/r0["n"]) >= -1,
               behind=100*(t["rb"]/max(t["nb"], 1)-r0["rb"]/max(r0["nb"], 1)) >= -1,
               exact=t["exact"]-r0["exact"] >= -2, false=t["false"]-r0["false"] <= 3,
               cabinet=t["found"]-r0["found"] >= -1, certified=t["cert"]-r0["cert"] >= -1,
               stopped=t["node_stopped"]-r0["node_stopped"] <= 2)
    print(f"| {l} | {b} / {w} / {len(cases)-b-w} | {net:+.0f} | {sign_p(w, b):.3f} | "
          + " | ".join(("pass" if v else "FAIL") for v in chk.values())
          + f" | {'pass' if all(chk.values()) else 'fail'} |")

# mechanism readouts (registered): discovery, suppression, order, convergence
w0 = "OPTW0" if "OPTW0" in labels else None
new = [l for l in labels if l in ("WG", "WS")]
if w0:
    print(f"\nDiscovery: true lines {w0} holds and {ref} lacks (cabinet lines in brackets), and how many each arm holds; "
          f"suppression: false lines {w0} holds and {ref} avoids, and how many each arm avoids.\n")
    print("| case | discovery lines (cabinet) | " + " | ".join(f"{l} holds" for l in new)
          + " | suppression lines | " + " | ".join(f"{l} avoids" for l in new) + " |")
    print("| --- | ---: |" + " ---: |"*len(new) + " ---: |" + " ---: |"*len(new))
    S = defaultdict(int)
    for n in cases:
        if not (M[n][w0] and M[n][ref]):
            continue
        f = case_of(rows[n][ref][0])
        roots = {tuple(rl) for rl in f.root_lines()}
        disc = M[n][w0]["true_got"]-M[n][ref]["true_got"]
        supp = M[n][w0]["false_got"]-M[n][ref]["false_got"]
        if not disc and not supp:
            continue
        S["disc"] += len(disc); S["disc_cab"] += len(disc & roots); S["supp"] += len(supp)
        hold = [len(disc & M[n][l]["tree"]) if M[n][l] else 0 for l in new]
        avoid = [len(supp-M[n][l]["tree"]) if M[n][l] else 0 for l in new]
        for l, h, a in zip(new, hold, avoid):
            S["hold", l] += h; S["avoid", l] += a
        print(f"| {short(n)} | {len(disc)} ({len(disc & roots)}) | " + " | ".join(map(str, hold)) + f" | {len(supp)} | "
              + " | ".join(map(str, avoid)) + " |")
    print(f"| all | {S['disc']} ({S['disc_cab']}) | " + " | ".join(str(S['hold', l]) for l in new) + f" | {S['supp']} | "
          + " | ".join(str(S['avoid', l]) for l in new) + " |")

print("\nOrder and convergence (per arm, over its passes): passes with lines priced; passes whose new lines' widths "
      "differ between the rules; passes where the other rule's prices would not accept the selected tree that this "
      "rule accepted, or would accept the selected tree this rule rejected (a sufficient sign only); passes that kept "
      "T_k; the cap reached; mean passes per run; stops other than stable.\n")
print("| arm | passes priced | widths differ | other rule differs | kept T_k | cap reached | mean passes | not stable |")
print("| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |")
for l in new:
    c = defaultdict(int)
    for n in cases:
        m = M[n][l]
        if not m:
            continue
        c["runs"] += 1; c["passes"] += m["passes"]; c["unstable"] += not m["stop"].startswith("stable")
        for p in m["priced"]:
            if not p:
                continue
            c["priced"] += bool(p.get("lines"))
            c["differ"] += bool(p.get("widths_differ"))
            if p.get("lines") and "other_accepts_selected" in p and p["other_accepts_selected"] != (not p.get("kept_start")):
                c["other"] += 1
            c["kept"] += bool(p.get("kept_start")); c["cap"] += bool(p.get("cap_reached"))
    print(f"| {l} | {c['priced']} | {c['differ']} | {c['other']} | {c['kept']} | {c['cap']} | "
          f"{c['passes']/max(c['runs'], 1):.2f} | {c['unstable']} |")
if len(new) == 2:
    differ = [short(n) for n in cases if M[n][new[0]] and M[n][new[1]] and M[n][new[0]]["tree"] != M[n][new[1]]["tree"]]
    print(f"\nCases where {new[0]}'s and {new[1]}'s trees differ: {len(differ)} {differ}")
