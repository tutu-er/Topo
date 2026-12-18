"""DUAL path audit (EXPERIMENTS.md, "Decisions on the consolidated plan and phase P0", D2; PAPER_PLAN_2026-12-18.md R4):
WG's node price is a complexity correction for newly generated lines in the joint Re-selection, outside H; DUAL's final
choice (leader_fixed.job_dual: the lower plain H of the new-tree path T_N and the leader path T_L, both through the
arm's loop; a tie within 1e-9 keeps T_N) uses plain H. The audit asks, per case: which path DUAL chose and H_N, H_L;
whether lines WG's Re-selection price rejected on the T_N path are in the final tree through the T_L path; how often
that changes the final tree; whether it helps or hurts MAST.

What end_*.json records (leader_fixed.job_dual at ea6c5b7, read here): why.D (path, H, H_N, H_L, identical); trees
(D, N:every, L:every, N0 = the first tree on all data, L0 = the hour-24 leader on the model's leaves, logged); meas
(the same trees' accuracy); runs.{N,L}:every.passes[k].log = identify.pass_log (H and trees at each stage, lines
added, removed by the selection, swaps, polish moves, generation scans, and for WG/WS the priced record:
lines with c_gen, c_start, both prices, the charge and the raw gain at generation; selected_new, rejected_new,
dropped_old, kept_start, the selection's status and penalised values). So, per case, recoverable:
  - the lines the priced Re-selection did not keep on the T_N path (rejected_new, per pass, with their charge and raw
    gain at generation), and whether each is in T_N's final tree (re-entered later), in T_L^0, in T_L's final tree,
    in DUAL's tree, and true or false (meters against the truth);
  - DUAL's lines not in T_N's final tree, by origin: in T_L^0 (never charged), generated and selected on the T_L path
    (charged there), or made by a swap or the polish on the T_L path;
  - MAST of DUAL against N-only (meas D against meas N:every) on every case, and on the cases a rejected line returns.
Not recoverable (see the logging note the report prints): whether the price, not H, decided a rejection (the
unpriced selection over the same pool, or each rejected line's plain-H gain in the selected tree, is not logged); and,
for a line T_L^0 brings in, what WG's price would have charged it and its plain-H gain in T_N's final tree.
For arms without a priced Re-selection (OPT = W2: the price at generation) the generation scans give the lines the
generation price refused (raw_best not accepted at a scan); they are reported as a stand-in, labelled so.

Run from a topology_study at ea6c5b7 or later (PYTHONPATH=.), one process:
    python -B dual_audit.py LABEL=END_JSON [LABEL=END_JSON ...] [--seeds 81-86] > dual_audit.md
Seeds above 92 are refused before any case is built."""
import argparse
import json
from collections import Counter, defaultdict

from ptid.method.labels import grouping
from ptid.method.sets import canonical
from ptid.runs import main_cases as mc

MAX_SEED = 92
OLD_M = "old battery world (superseded by D20)"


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


TRUTH = {}


def truth(name):
    if seed(name) > MAX_SEED:
        raise SystemExit(f"refused: {name} is a confirmation seed (> {MAX_SEED})")
    if name not in TRUTH:
        _, _, pool, layout, draw, _, s = name.split("_")
        f = mc.make_main(layout, int(s[1:]), int(draw), pool)
        TRUTH[name] = (set(canonical(f.truth()[0])), f.n)
    return TRUTH[name]


def L(C):
    return tuple(sorted(int(i) for i in C))


def tset(T):
    return {L(C) for C in T}


def rejected(run):
    """The lines the path's priced Re-selection did not keep: {line: dict(pass, charge, raw gain, widths, mechanism)};
    for a loop without a priced record, the lines the generation price refused (W2's scans), labelled."""
    out, kind = {}, None
    for k, p in enumerate(run["passes"]):
        log = p.get("log") or {}
        pr = log.get("priced")
        if pr:
            kind = "Re-selection price (WG/WS)"
            info = {L(x["line"]): x for x in pr.get("lines", [])}
            for C in pr.get("rejected_new", []):
                x = info.get(L(C), {})
                out.setdefault(L(C), dict(passes=[], charged_h=x.get("charged_h"), raw_h=x.get("raw_h"),
                                          c_gen=x.get("c_gen"), c_start=x.get("c_start"),
                                          kept_start=bool(pr.get("kept_start")), status=pr.get("status")))["passes"].append(k)
            continue
        for s in log.get("scans", []):
            rb = s.get("raw_best") or {}
            node = [x for x in s.get("nodes", []) if x.get("children") == rb.get("children")]
            price = max((x.get("w_h") or x.get("price_h") or 0. for x in node), default=None)
            out_ = any(x.get("priced_out") for x in node) or (price is not None and (rb.get("gain_h") or 0) <= price)
            if rb.get("line") and (rb.get("gain_h") or 0) > 0 and out_ and \
                    (s.get("best") is None or L(s["best"]) != L(rb["line"])):
                kind = kind or "generation price (W1/W2 scans: the raw best line priced out; stand-in, not WG's rule)"
                out.setdefault(L(rb["line"]), dict(passes=[], charged_h=price, raw_h=rb.get("gain_h"),
                                                   c_gen=rb.get("children"), c_start=None, kept_start=None,
                                                   status=None))["passes"].append(k)
    return out, kind


def entered_on(run, C):
    """How line C entered the path's tree: 'start' (its pass-0 start tree), 'generation' (added and kept by a pass's
    generation and selection), 'swap/polish' (first seen after a pass's swaps or polish), or None."""
    for p in run["passes"]:
        log = p.get("log") or {}
        tr = log.get("trees") or {}
        if C in tset(tr.get("start", [])):
            return "start"
        if C in tset(tr.get("price", [])):
            return "generation"
        if C in tset(tr.get("swap", [])) or C in tset(tr.get("polish", [])) or C in tset(tr.get("prune", [])):
            return "swap/polish"
    return None


def audit(name, rec):
    true, n = truth(name)
    is_true = lambda C: (grouping(C, n) in true) if grouping(C, n) else None
    w = rec["why"]["D"]
    runs, trees = rec["runs"], rec["trees"]
    D, TN, TL, L0 = (tset(trees[k]) for k in ("D", "N:every", "L:every", "L0"))
    rej, kind = rejected(runs["N:every"])
    rows = []
    for C, x in sorted(rej.items(), key=lambda kv: (len(kv[0]), kv[0])):
        rows.append(dict(line=list(C), size=len(C), meters=len(grouping(C, n) or ()), true=is_true(C), **x,
                         in_N_final=C in TN, in_L0=C in L0, in_L_final=C in TL, in_D=C in D,
                         via_L=w["path"] == "L" and C in D and C not in TN,
                         L_entry=entered_on(runs["L:every"], C) if C in TL else None))
    extra = sorted(D-TN, key=lambda C: (len(C), C)) if w["path"] == "L" else []
    origin = []
    for C in extra:
        o = "T_L^0 (never charged)" if C in L0 else entered_on(runs["L:every"], C) or "unknown"
        origin.append(dict(line=list(C), meters=len(grouping(C, n) or ()), true=is_true(C), origin=o,
                           rejected_on_N=C in rej))
    meas = rec.get("meas") or {}
    kd, kn = (meas.get(k, {}).get("kept") for k in ("D", "N:every"))
    return dict(name=name, group="M" if name.split("_")[3].startswith("M") else "A", n=n, path=w["path"],
                H_N=w["H_N"], H_L=w["H_L"], identical=w["identical"], shared=runs["L:every"].get("shared", False),
                kind=kind, rejected=rows, D_not_N=origin, kept_D=kd, kept_N=kn,
                changes=w["path"] == "L" and D != TN, returned=any(r["via_L"] for r in rows),
                loop_arm=rec.get("loop_arm"), select_price=(rec.get("loop_rule") or {}).get("select_price", ""))


def yn(x):
    return "-" if x is None else "yes" if x else "no"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("ends", nargs="+", help="LABEL=END_JSON")
    ap.add_argument("--seeds", default="81-86")
    a = ap.parse_args()
    seeds = seeds_of(a.seeds)
    if any(s > MAX_SEED for s in seeds):
        raise SystemExit(f"refused: seeds above {MAX_SEED} are confirmation seeds")
    print("# DUAL path audit (D2): lines the T_N path's price rejected, returning through the leader path\n")
    for spec in a.ends:
        lab, _, path = spec.partition("=")
        E = json.load(open(path, encoding="utf-8"))
        res = [audit(c, r) for c, r in sorted(E.items()) if seed(c) in seeds]
        arms = Counter((r["loop_arm"], r["select_price"]) for r in res)
        kinds = Counter(r["kind"] for r in res if r["kind"])
        print(f"## {lab} ({path.replace(chr(92), '/').rsplit('/', 1)[-1]}; {len(res)} cases; loop {dict(arms)})\n")
        print(f"Rejection source on the T_N path: {dict(kinds) or 'none logged (no priced record, no refused line)'}. "
              f"M-set days: {OLD_M}.\n")
        print("| case | path | H_N | H_L | H_L - H_N | same tree | rejected on T_N (lines) | of them in DUAL's tree via "
              "T_L | in T_L^0 | re-entered on T_N | DUAL lines not on T_N's tree: from T_L^0 / generated on T_L / "
              "swap or polish (false) | MAST kept: DUAL / N-only |")
        print("| --- | --- | ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: | --- | --- |")
        for r in res:
            org = Counter(o["origin"] for o in r["D_not_N"])
            fl = sum(o["true"] is False for o in r["D_not_N"])
            print(f"| {short(r['name'])}{' (M, old world)' if r['group'] == 'M' else ''} | {r['path']} | {r['H_N']:.3f} | "
                  f"{r['H_L']:.3f} | {r['H_L']-r['H_N']:+.3f} | {yn(r['identical'])} | {len(r['rejected'])} | "
                  f"{sum(x['via_L'] for x in r['rejected'])} | {sum(x['in_L0'] for x in r['rejected'])} | "
                  f"{sum(x['in_N_final'] for x in r['rejected'])} | "
                  + (f"{org['T_L^0 (never charged)']} / {org['generation']} / {org['swap/polish']} ({fl})"
                     if r["path"] == "L" else "-")
                  + f" | {r['kept_D']} / {r['kept_N']} |")
        # the rejected lines in detail
        det = [(r, x) for r in res for x in r["rejected"]]
        if det:
            print("\nRejected lines on the T_N path (charge and raw gain at generation, H units; true = the line's "
                  "meters are a true line):\n")
            print("| case | line (meters) | true | passes | charged | raw gain | c_gen / c_start | pass kept T_k | "
                  "in T_N's final | in T_L^0 | in T_L's final (entered) | in DUAL's tree | via T_L |")
            print("| --- | --- | --- | --- | ---: | ---: | --- | --- | --- | --- | --- | --- | --- |")
            for r, x in det:
                print(f"| {short(r['name'])} | {x['size']} leaves ({x['meters']}) | {yn(x['true'])} | {x['passes']} | "
                      f"{x['charged_h'] if x['charged_h'] is not None else '-'} | {x['raw_h'] if x['raw_h'] is not None else '-'} | "
                      f"{x['c_gen']} / {x['c_start']} | {yn(x['kept_start'])} | {yn(x['in_N_final'])} | {yn(x['in_L0'])} | "
                      f"{yn(x['in_L_final'])}{' ('+x['L_entry']+')' if x['L_entry'] else ''} | {yn(x['in_D'])} | "
                      f"{yn(x['via_L'])} |")
        # summary
        L_ = [r for r in res if r["path"] == "L"]
        ch = [r for r in res if r["changes"]]
        ret = [r for r in res if r["returned"]]
        retch = [r for r in ret if r["changes"]]
        d = lambda rs: (sum((r["kept_D"] or 0)-(r["kept_N"] or 0) for r in rs),
                        sum((r["kept_D"] or 0) > (r["kept_N"] or 0) for r in rs),
                        sum((r["kept_D"] or 0) < (r["kept_N"] or 0) for r in rs))
        nrej = sum(len(r["rejected"]) for r in res)
        nret = sum(x["via_L"] for r in res for x in r["rejected"])
        tf = Counter(x["true"] for r in res for x in r["rejected"] if x["via_L"])
        print("\nSummary:\n")
        print(f"- path L chosen: {len(L_)} of {len(res)} cases ({sum(r['identical'] for r in L_)} with the same tree as "
              f"T_N); a shared T_L^0 = T_N^0 in {sum(r['shared'] for r in res)}")
        for nm, rs in (("DUAL's tree differs from N-only's", ch), ("a T_N-rejected line returns through T_L", ret),
                       ("... and the final tree changes", retch)):
            net, b, wv = d(rs)
            print(f"- {nm}: {len(rs)} cases {[short(r['name']) for r in rs]}; MAST DUAL against N-only {net:+d} "
                  f"meters, better {b} / worse {wv}")
        print(f"- lines rejected on T_N: {nrej} in {sum(bool(r['rejected']) for r in res)} cases; returned through "
              f"T_L into DUAL's tree: {nret} (true {tf[True]}, false {tf[False]}); of the rejected, in T_L^0: "
              f"{sum(x['in_L0'] for r in res for x in r['rejected'])}; re-entered on T_N itself: "
              f"{sum(x['in_N_final'] for r in res for x in r['rejected'])}")
        org = Counter(o["origin"] for r in L_ for o in r["D_not_N"])
        fo = Counter(o["origin"] for r in L_ for o in r["D_not_N"] if o["true"] is False)
        print(f"- on the path-L cases, DUAL's lines not in T_N's final tree: {sum(org.values())} ({dict(org)}); false: "
              f"{sum(fo.values())} ({dict(fo)})")
        print()
    print("## Logging needed for the P1 reruns (not recoverable from the outputs above)\n")
    print("Minimal, logging only, in leader_fixed.job_dual after both refine() calls (the model is in hand; no new MIQP, "
          "no change to any tree or choice):\n"
          "1. for every line in any T_N pass's priced.rejected_new: its plain-H gain in T_N's final tree, "
          "H(T_N) - H(T_N + C) when T_N + C is laminar (else the crossing lines), and its WG price at its parent's "
          "width in T_N's final tree; the same for T_L's rejected lines in T_L's final tree;\n"
          "2. for every line of DUAL's tree not in T_N's final tree: its origin (T_L^0, generated on T_L, swap or "
          "polish; as above), its plain-H gain in T_N's final tree (H(T_N) - H(T_N + C) if laminar) and the WG price "
          "it would pay there (node_price at the parent's width, the c >= 3 rule): whether WG's admission rule would "
          "have admitted it on the T_N path;\n"
          "3. H(T_L^0) and H(T_N^0) on the day's model and H of DUAL's tree under WG's price relative to T_N^0 "
          "(the sum of the prices of DUAL's lines not in T_N^0), so a case where the plain-H choice and a priced "
          "choice would differ is flagged (a reading only; D2 keeps plain H).\n"
          "Item 1 tells a rejection by the price (plain gain > 0, below the charge) from one by H (plain gain <= 0); "
          "items 2-3 measure the regularisation DUAL's plain-H choice can undo. Each is one Fitter evaluation per "
          "line (a handful per case).")


if __name__ == "__main__":
    main()
