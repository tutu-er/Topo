"""The rows of the production package (`python -m ptid.prop ... --out FILE.jsonl`) as the records that every table is made from. No search.

    python -B rows.py OUT.json FILE.jsonl [FILE.jsonl ...]        checks every row, writes OUT.json (the form of RUNS/EVID/adopted.json) and prints the accuracy, solver and money tables

Needs on the path a checkout of the production code that also holds the study's code (exp/prop_consolidated_20270101: ptid/prop, ptid/method, ptid/runs).

Every number of a record is computed twice and must agree exactly: by the study's own functions, which made all earlier records (paper/scripts/collect.py, ../certificates/, ../validation/economics.py), and by the package, which
stored it in the row. Before that a row must pass ../validation/rows.py (settings, code, DUAL's choice, sums, the methods of a case together) and the package's own check. One refused row stops the reader: no table is made
from a part of the files.

A record has the fields of collect.rec, collect.certs and collect.economics, so lib.pick, lib.total, lib.pair and evidence.py read old and new records alike. Points: "8+0" (ordinary days), "5+1" (one probing day), and
"5+0" (the start tree of a probing day: accuracy only, the package makes no certificates for it); " other" is added for a layout outside the eight main ones, so the two sets are never pooled. Not recorded by the package and
therefore absent, never 0: violations, at_limit and kwh_over by kind (the row counts `outside`, which must be 0)."""

import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent), str(HERE.parents[2]/"paper/scripts"), str(HERE.parent/"certificates")]
import certificates as K  # noqa: E402
import collect as C  # noqa: E402
import lib as L  # noqa: E402
from ptid.prop.evaluation.check import problems  # noqa: E402
from ptid.prop.resources.cases import EVALUATED  # noqa: E402
from validation import economics, rows as V  # noqa: E402
from validation.settings import Refused  # noqa: E402

ACCURACY = dict(n="n", kept="kept", right="right", rb="behind_right", nb="behind", cab="cabinets_found", cabs="cabinets", false="false", missed="missed", false_cab="false_junctions", f1="f1", exact="exact")     # record: row
MONEY = dict(settled="settled", committed="committed", kwh="kwh_accepted", kwh_delivered="kwh_delivered", hours="hours", orders="orders", users="customers", at_cap="hours_at_cap")
DAY = ("settled", "committed", "kwh", "kwh_delivered", "hours", "orders", "users", "up", "down", "cap_kw", "at_cap", "util", "at_twelve", "short", "accepted", "stop", "exc_status", "order_status", "order_gaps", "leader_changes",
       "spent_after", "open_start", "open_last", "hourly_cost", "day_seconds")
TEXT = ["data and method", "trees", "tree problems (node and tree MIQPs)", "stopped by time", "largest gap left, H", "hourly orders solved", "stopped at 20 s", "certificate problems stopped"]
CASH = ["data and method", "days", "CNY committed a day", "settled a day", "median spend, ratio to PROP", "kWh delivered a day", "hours with orders a day", "hours at the cap a day"]


def same(where, mine, row, names):
    """Refuses a row whose own numbers are not those of the study's functions."""
    bad = [f"{a}: {mine[a]} by the study's functions, {row[b]} in the row" for a, b in names.items()
           if (abs(mine[a]-row[b]) > 1e-9*max(1., abs(mine[a])) if isinstance(mine[a], float) or isinstance(row[b], float) else mine[a] != row[b])]
    if bad:
        raise Refused(f"{where}: "+"; ".join(bad))


def solver(s):
    """The topology MIQPs of a search, as collect.solves counts them. s: solvelog.summary."""
    gaps = [g for k in ("search_tree", "search_node") for g in s[k]["gaps_h"]]
    return dict(miqps=sum(s[k]["solves"] for k in ("search_tree", "search_node")), stopped=sum(s[k]["stopped"] for k in ("search_tree", "search_node")),
                max_gap=max((g for g in gaps if g is not None), default=0.), unknown_gap=sum(g is None for g in gaps))


def certs(row):
    """The certificate counts of a row by the one definition (../certificates/certificates.py); the package tests every junction line of the found tree, so none is untested."""
    F, true = K.facts(C.case(row["case"])), {tuple(sorted(x)) for x in C.case(row["case"]).truth()[0]}
    got = {}
    for t in row["certificates"]:
        line = tuple(i for i in sorted(t["line"]) if i < F["n"])
        if line in got:
            raise Refused(f"{V.where(row)}: a line with two certificates")
        got[line] = bool(t["certified"])
    false = {x: c for x, c in got.items() if x not in true}
    q = K.count(row["tree"], F["n"], F["truth"], {x: c for x, c in got.items() if x in true},
                dict(tested=len(false), wrong=sum(false.values()), lines=list(false), wrong_lines=[x for x, c in false.items() if c]))
    same(V.where(row), dict(eligible=q["eligible_true"]+q["eligible_false"], eligible_true=q["eligible_true"], certified=q["certified"]+q["false_cert"], correct=q["certified"], wrong=q["false_cert"]), row["certificate_count"],
         {k: k for k in ("eligible", "eligible_true", "certified", "correct", "wrong")})
    if q["untested"] or q["outside"]:
        raise Refused(f"{V.where(row)}: {q['untested']} junction lines without a test, {q['outside']} tests of other lines")
    return dict(certified=q["certified"], false_cert=q["false_cert"], cert_untested=0, cert_outside=0, cert_stopped=row["certificate_solver"]["test_node"]["stopped"])


def point(row, start=False):
    layout, d = row["case"].split("_")[3], row["days"]
    return (f"{d}+0" if row["method"] == V.ORDINARY else f"{d-1}+0" if start else f"{d-1}+1")+("" if layout in EVALUATED else " other")


def record(row, plan=None):
    """The record of an accepted row. plan: for a spending rule, the settled money of PROP's day on the same case."""
    name, ordinary = row["case"], row["method"] == V.ORDINARY
    found = problems(row)
    if found:
        raise Refused(f"{V.where(row)}: the package's own check: {found}")
    search = row["search"] if ordinary else row["end"]
    r = C.rec(name, point(row), "PROP" if ordinary else row["method"], row["tree"], row.get("repetition", 1), **certs(row), solver=solver(search["solver"]))
    same(V.where(row), r, dict(row["accuracy"], exact=int(row["accuracy"]["exact"])), ACCURACY)
    if not r["split"]:
        raise Refused(f"{V.where(row)}: the junction lines of the tree are not the found and the false ones")
    if ordinary:
        return dict(r, seconds=search["seconds"], stop=search["stop"], npass=len(search["passes"]))
    day, runs, kept = row["day"], row["end"]["runs"], lambda T: C.measures(name, T)["kept"]
    e = C.economics(V.as_stored(row), day["cap_kw"])
    same(V.where(row), e, row["economics"], MONEY)
    r.update({k: e[k] for k in DAY}, outside=sum(h["delivery"]["outside"] for h in day["hours"]), most=max((len(h["order"]) for h in day["hours"]), default=0), dual_seconds=row["end"]["seconds"],
             path={"new": "N", "leader": "L"}[row["end"]["path"]], kept_TN=kept(runs["new"]["tree"]), kept_TL=kept(runs["leader"]["tree"]), kept_leader=kept(day["leader"]), kept_first=kept(runs["new"]["start"]))
    if row["method"] in V.RULES:
        r["spend_ratio"] = e["settled"]/plan if plan > 0. else None
    return r


def start_record(row):
    """The start tree of a probing day: what the ordinary days before it gave."""
    s = row["start"]
    return C.rec(row["case"], point(row, True), "PROP", s["tree"], solver=solver(s["solver"]), seconds=s["seconds"])


def records(paths):
    """(records, files, code) of accepted rows. The start tree that the methods of a case share stands once."""
    rows, files, code = V.accepted(paths)
    paid = {(r["case"], r["days"]): r["economics"]["settled"] for r in rows if r["method"] == "PROP"}
    out = [record(r, paid.get((r["case"], r["days"]))) for r in rows]
    starts = {(r["case"], r["days"]): start_record(r) for r in rows if r.get("start")}
    have = {(r["case"], r["point"]) for r in out}
    return out+[s for s in starts.values() if (s["case"], s["point"]) not in have], files, code


# ------------------------------------------------------------------ tables
def tables(R):
    """Markdown: accuracy first, then the solver check and the money. A paired difference stands only where a method has PROP's cases."""
    from evidence import HEAD, md, row as line
    order = lambda m: (V.METHODS.index(m) if m in V.METHODS else 9, m)
    out = []
    for p in sorted({r["point"] for r in R}, key=lambda p: (" other" in p, p)):
        acc, work, cash = [], [], []
        for part, name in (("A", "homes"), ("M", "microgrids"), ("A+M", "all")):
            X = {m: L.pick(R, p, m, part) for m in sorted({r["method"] for r in R if r["point"] == p}, key=order)}
            if part == "A+M" and len({r["set"] for r in R if r["point"] == p}) == 1:
                continue
            ref = X.get("PROP")
            for m, x in X.items():
                if not x:
                    continue
                each = [r for c in x.values() for r in c["all"]]
                acc.append(line(f"{name}: {m}", x, ref if m != "PROP" and ref and set(ref) == set(x) else None))
                status = [s for r in each for s, k in (r.get("order_status") or {}).items() for _ in range(k)]
                work.append([f"{name}: {m}", len(each), sum(r["solver"]["miqps"] for r in each), sum(r["solver"]["stopped"] for r in each), f"{max(r['solver']['max_gap'] for r in each):.2f}", len(status) or "-",
                             sum(s != "optimal" for s in status) if status else "-", sum(r["cert_stopped"] for r in each) if "cert_stopped" in each[0] else "-"])
                if "settled" in each[0]:
                    mean, money = (lambda k: sum(c[k] for c in x.values())/len(x)), lambda Z: {c: [r["settled"] for r in z["all"]] for c, z in Z.items()}
                    q = economics.spend(money(x), money(ref)) if m in V.RULES and ref and set(ref) == set(x) else None
                    cash.append([f"{name}: {m}", len(each), f"{mean('committed'):.0f}", f"{mean('settled'):.0f}", "-" if q is None or q["median"] is None else f"{q['median']:.3f}"+(f" ({len(q['zero'])} cases without)" if q["zero"] else ""),
                                 f"{mean('kwh_delivered'):.1f}", f"{mean('hours'):.1f}", f"{mean('at_cap'):.1f}"])
        out += [f"## {p}", "", *md(HEAD, acc), *md(TEXT, work), *(md(CASH, cash) if cash else [])]
    return "\n".join(out)


def main(out, *paths):
    try:
        R, files, code = records(paths)
    except Refused as x:
        raise SystemExit(f"REFUSED\n{x}")
    Path(out).write_text(json.dumps(dict(records=R, waiting=[], code=code, files=files)), encoding="utf-8", newline="\n")
    print(tables(R))
    print(f"ROWS PASSED {sum(f['rows'] for f in files.values())} rows of {len(files)} files, {len(R)} records; code {code['package']} {code['sha256']}")


if __name__ == "__main__":
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    main(*sys.argv[1:])
