"""Compare two traces of trace.py: python -B compare.py A.json B.json [--tolerance 0]

Every field that both traces hold is compared, hour by hour. Identical means equal as Python numbers, so to the last bit;
with a tolerance, numbers may differ by it relative to their size (1 below that). A field that only one trace has is named.

The study's log says some things in less detail, and `normal` brings both sides to it. Only these are compared more coarsely:
  the kWh delivered     to 4 decimals (the change that the meters see is compared bit by bit, as `change`)
  DUAL's passes         the number of new lines, not which (the trees at the start and the end are compared line by line)
  the gaps at the end   to 0.01, those below 9
  words                 Gurobi's status and the reason a search stopped, by their meaning
  RAND-H, RAND-F, EXC   without the questions' weights and the filtered menu: no such rule uses a weight, and the study
                        writes neither of them for these rules (the offers and the orders are compared)"""
import argparse
import json
from pathlib import Path

ONE_SIDED = {"code", "source", "raw", "dual_raw", "tested_false"}         # notes of one side, never compared
SPENDING = ("RAND-H", "RAND-F", "EXC")
ROUNDED = {"end_gaps"}                                          # the study stores them to 0.01: see `rounded`


def differ(a, b, tol, path=""):
    """[(path, a, b)] of the values that differ."""
    if isinstance(a, dict) and isinstance(b, dict):
        out = [(f"{path}/{k}", "-" if k not in a else "there", "-" if k not in b else "there") for k in sorted({*a} ^ {*b})]
        return out+[d for k in a if k in b for d in differ(a[k], b[k], tol, f"{path}/{k}")]
    if isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            return [(path, f"{len(a)} items", f"{len(b)} items")]
        return [d for i, (x, y) in enumerate(zip(a, b)) for d in differ(x, y, tol, f"{path}/{i}")]
    if a == b or type(a) in (int, float) and type(b) in (int, float) and abs(a-b) <= tol*max(1., abs(a), abs(b)):
        return []
    return [(path, a, b)]


def status(x):
    return {2: "optimal", 9: "time limit"}.get(x, x)


def normal(t):
    """A trace without its one-sided notes, in the detail of the study's log."""
    t = json.loads(json.dumps({k: v for k, v in t.items() if k not in ONE_SIDED | ROUNDED}))
    for part in (t.get("dual", {}).get(k, {}) for k in ("new", "leader")):
        for p in part.get("passes", ()):
            p["new"] = p["new"] if isinstance(p["new"], int) else len(p["new"])
        if "stop" in part:
            part["stop"] = part["stop"].split(":")[0]
    t.get("dual", {}).pop("model", None)                        # the study does not write it; both scores H are made with it
    for h in t["hours"]:
        h["solver"] = [] if h["solver"] == [None]*3 else [status(x) for x in h["solver"]]
        if t["method"] in SPENDING:
            h.pop("weight", None), h.pop("kept", None)
        if "kwh" in h:
            h["kwh"] = round(h["kwh"], 4)
        h["expected"] = h["expected"] if h["solver"] or t["method"] != "PROP" else {}
    return t


def compare(a, b, tol=0.):
    x, y = normal(a), normal(b)
    only = sorted({*x} ^ {*y})
    for k in only:
        x.pop(k, None), y.pop(k, None)
    out = differ(x, y, tol)
    if "end_gaps" in a and "end_gaps" in b:                     # one of them rounded to 0.01 and cut at 2 M
        near = {k for t in (a, b) for k, g in t["end_gaps"].items() if g < 9.}
        out += [(f"/end_gaps/{k}", a["end_gaps"].get(k), b["end_gaps"].get(k)) for k in sorted(near)
                if abs(a["end_gaps"].get(k, 99.)-b["end_gaps"].get(k, 99.)) > .00501]
    return out, only


def said(t):
    """What was compared, in numbers."""
    if "algorithm1" in t:
        g = t["algorithm1"]
        return f"Algorithm 1: {len(g['passes'])} passes, {len(g['tree'])} lines, H {g['H']:.6f}"
    H, d = t["hours"], t["dual"]
    orders = [h for h in H if h["order"]]
    return (f"{len(H)} hours, {sum(len(v) for h in H for v in h['offers'].values())} offers, {sum(len(h['H']) for h in H)} scores, "
            f"{sum(len(h['kappa']) for h in H)} kappa, {len(orders)} hours with {sum(len(h['order']) for h in orders)} orders "
            f"({sum(h['cost'] for h in H):.2f} CNY committed, {sum(h['settled'] for h in H):.2f} settled, "
            f"{sum(h['kwh'] for h in H):.2f} kWh delivered), questions built {H[-1]['asked']} times, the leader {t['leader_name']}; "
            f"DUAL {d['path']}: H {d['H_new']!r} and {d['H_leader']!r} in {len(d['new']['passes'])} and {len(d['leader']['passes'])} "
            f"passes; MAST {t['accuracy']['kept']} of {t['accuracy']['n']}, {t['accuracy']['right']} right paths, "
            f"{t['accuracy']['found']} lines, {t['accuracy']['false']} false; "
            f"{sum(c['certified'] for c in t['certificates'].values())} of {len(t['certificates'])} junction lines certified")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("a", type=Path)
    ap.add_argument("b", type=Path)
    ap.add_argument("--tolerance", type=float, default=0.)
    o = ap.parse_args()
    a, b = (json.loads(p.read_text(encoding="utf-8")) for p in (o.a, o.b))
    if (a["case"], a["method"], a["work"]) != (b["case"], b["method"], b["work"]):
        raise SystemExit("traces of two different runs")
    bad, only = compare(a, b, o.tolerance)
    print(f"{a['case']}, {a['method']}: {a['code']} and {b['code']}{f', only on one side: {only}' if only else ''}")
    print(f"  source digests {a.get('source')} and {b.get('source')}; each solve at most {a['work']:g} work units")
    print(f"  {said(a)}")
    print("  IDENTICAL" if not (bad or only) else f"  {len(bad)} DIFFERENCES, {len(only)} fields on one side only")
    for p, x, y in bad[:25]:
        print("   ", p, str(x)[:110], "|", str(y)[:110])
    return bool(bad or only)


if __name__ == "__main__":
    raise SystemExit(main())
