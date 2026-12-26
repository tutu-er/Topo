"""P0.1 to P0.3 (PLAN_SF.md): the seven feeders' recorded consumption, the screening, and the networks before and after it. No fits, no runs.

  python sf_audit.py OUT.md OUT.json

Every number comes from the dataset's own tables and profile files, read here again: the customers below a feeder by a trace of its own (not the
case code's), the profiles from their files. The case code (ptid.runs.screened_case) is then compared with it."""

import collections
import json
import sys

import numpy as np

EXPECT = dict(F101=(50, 2, 39), F397=(68, 1, 59), F34=(78, 4, 61), F95=(74, 8, 61), F83=(51, 1, 43), F100=(49, 1, 41), F36=(52, 0, 44))    # the user's reference numbers
ORDER = ("F83", "F101", "F100", "F397", "F34", "F95", "F36")
HOURS, KW = 120, .05


def trace(head, pcc):
    """The buses below a feeder's first bus, from the line and fuse tables."""
    from ptid.cases import edp_feeder as E
    adj = collections.defaultdict(set)
    for file in ("Line_indexed_check.txt", "fuse_indexed.txt"):
        for s in E._lines(file):
            m = E.ELEMENT.search(s)
            if m:
                adj[m.group(2)].add(m.group(3))
                adj[m.group(3)].add(m.group(2))
    seen, todo, stop = {head}, [head], E.transformer_buses() | {pcc}
    while todo:
        for v in adj[todo.pop()]-seen-stop:
            seen.add(v)
            todo.append(v)
    return seen


def consumption(x):
    from ptid.cases import edp_feeder as E
    from ptid.runs import screened_case as SC
    head = SC.BASES[x]
    at, below = E.loads_at("edp"), trace(head, SC.PCC[head])
    C = [c for b in sorted(below) for c in at.get(b, [])]
    P = np.array([np.loadtxt(E.RUN/"day_20_profile"/c[3]) for c in C])
    assert P.shape[1] == 481 and (P >= 0).all()
    d20, d5 = P[:, :480], P[:, :HOURS]
    five = d5.mean(1)
    keep = five >= KW
    names = [c[0] for c in C]
    assert set(names) == {c[0] for c in E.customers(head)} and {n for n, k in zip(names, keep) if k} == {c[0] for c in E.customers(head+"s")}, x
    live = [r.tobytes() for r in P if r.std() > 0]
    kwh, on = d20.sum(1)/20, d20.std(1) > 0
    day = d20.reshape(len(P), 20, 24)
    return dict(customers=len(P), three_phase=sum(len(c[2]) == 3 for c in C), single=sum(len(c[2]) == 1 for c in C), zero20=int((d20.max(1) == 0).sum()), zero5=int((d5.max(1) == 0).sum()),
                below=int((~keep).sum()), kept=int(keep.sum()), kept_three=sum(len(c[2]) == 3 for c, k in zip(C, keep) if k), below20=int((d20.mean(1) < KW).sum()),
                constant=int((P.std(1) == 0).sum()), same=len(live)-len(set(live)), near=sorted(round(float(v), 4) for v in five if .045 <= v < .055),
                late=[(n, round(float(a), 3), round(float(b), 3)) for n, a, b, k in zip(names, five, d20[:, HOURS:].mean(1), keep) if not k and b >= KW],
                dropped=[(n, round(float(a), 4)) for n, a, k in zip(names, five, keep) if not k and a > 0],
                kwh=np.quantile(kwh[keep], (0, .25, .5, .75, 1)).round(2).tolist(), peak=np.quantile(d20.max(1)[keep], (0, .25, .5, .75, 1)).round(2).tolist(),
                vary=np.quantile((d20.std(1)[keep]/d20.mean(1)[keep]), (0, .25, .5, .75, 1)).round(2).tolist(),
                day_to_day=float(np.median((day.sum(2).std(1)/np.maximum(day.sum(2).mean(1), 1e-9))[keep & on])),
                energy=float(d20.sum()), kept_energy=float(d20[keep].sum()), after=float(d20[~keep][:, HOURS:].sum()/d20[:, HOURS:].sum()), first=float(d20[~keep][:, :HOURS].sum()/d20[:, :HOURS].sum()))


def network(feeder):
    """The reduced tree of a feeder: its lines (customers below, milliohm a phase), depth and loaded buses."""
    from ptid.cases import edp_feeder as E
    from ptid.runs import feeder_case as FC
    sp, (kids, roots) = E.spec(feeder), FC.structure(feeder)
    f = FC.FeederCase(kids=kids, roots=roots, feeder=feeder, drop=sp["drop"], three_phase=True)
    truth = f.truth()[0]
    lines = {tuple(t): None for t in truth}
    for (inside, a, b, _), t in zip(sp["roots"], f.root_lines()):
        lines[tuple(sorted(t))] = 1e3*E.path(feeder, a, b)[0]
    for j, ((b, a), m) in enumerate(zip(sp["kids"], f.kid_meters())):
        if f.kept(j) and len(m) > 1:
            lines[tuple(sorted(m))] = 1e3*E.path(feeder, a, b)[0]
    assert set(lines) == {tuple(t) for t in truth} and None not in lines.values() and len(set(lines)) == len(sp["roots"])+sum(f.kept(j) and len(m) > 1 for j, m in enumerate(f.kid_meters())), feeder
    S = [set(t) for t in lines]
    return dict(n=f.n, loaded=len(sp["kids"]), lines=sorted(((len(t), round(r, 2)) for t, r in lines.items()), reverse=True), shared=len(lines), junction=sum(any(b < a for b in S) for a in S),
                depth=max(sum(i in s for s in S) for i in range(f.n)), trunk=round(1e3*E.path(feeder, sp["pcc"], sp["cabinet"])[0], 2),
                tables=len(E.tree(feeder)), merged_below=[round(1e3*E.path(feeder, j, b)[0], 3) for b, j in sp["kids"] if b in sp["drop"] and b != j])


def main(md, js):
    import edp_wg
    edp_wg.install()
    from ptid.cases import edp_feeder as E
    from ptid.runs import screened_case as SC
    E.FEEDERS.update({SC.BASES[x]+"o": dict(pcc=SC.PCC[SC.BASES[x]], head=SC.BASES[x], drop_below=SC.DROP_BELOW) for x in ORDER})     # unscreened, 0.5 milliohm
    R = {x: dict(use=consumption(x), old=network(SC.BASES[x]+"o"), new=network(SC.BASES[x]+"s")) for x in ORDER}
    for x, (n, z, k) in EXPECT.items():
        u = R[x]["use"]
        got = (u["customers"], u["zero20"], u["kept"])
        print(x, got, "as expected" if got == (n, z, k) else f"EXPECTED {(n, z, k)}")
    L = ["# P0: customers and networks of the seven feeders", "", "Written by `sf_audit.py` from the dataset's tables and profiles. Recorded load (x 1), before any scale, noise, PV or battery.", "",
         "## Customers", "", "| feeder | customers | single / three-phase | zero in all 20 days | zero in the first 5 days | mean below 0.05 kW in the first 5 days | the same over 20 days | constant | equal profiles | **kept** | kept single / three-phase |",
         "|---|---:|---|---:|---:|---:|---:|---:|---:|---:|---|"]
    tot = collections.Counter()
    for x in ORDER:
        u = R[x]["use"]
        for k in ("customers", "zero20", "zero5", "below", "below20", "kept", "single", "three_phase", "kept_three", "constant", "same"):
            tot[k] += u[k]
    row = lambda x, u: f"| {x} | {u['customers']} | {u['single']} / {u['three_phase']} | {u['zero20']} | {u['zero5']} | {u['below']} | {u['below20']} | {u['constant']} | {u['same']} | **{u['kept']}** | {u['kept']-u['kept_three']} / {u['kept_three']} |"
    L += [row(x, R[x]["use"]) for x in ORDER]+[row("all", tot)]
    L += ["", "Constant: no change over the whole record (all of them are zero throughout). Equal profiles: customers with a non-constant profile that another customer has too.", "",
          "## Energy and the kept customers", "", "Quantiles: smallest, 25%, median, 75%, largest of the kept customers.", "",
          "| feeder | kWh in 20 days, all | kept | excluded, share of days 1-5 | of days 6-20 | kWh a day | peak hour, kW | standard deviation / mean | excluded, but at 0.05 kW or more later |", "|---|---:|---:|---:|---:|---|---|---|---|"]
    q = lambda v: " / ".join(f"{a:g}" for a in v)
    for x in ORDER:
        u = R[x]["use"]
        L.append(f"| {x} | {u['energy']:.0f} | {u['kept_energy']:.0f} ({100*u['kept_energy']/u['energy']:.1f}%) | {100*u['first']:.2f}% | {100*u['after']:.2f}% | {q(u['kwh'])} | {q(u['peak'])} | {q(u['vary'])} "
                 f"| {'; '.join(f'{a:.3f} then {b:.3f} kW' for _, a, b in u['late']) or 'none'} |")
    e, k = sum(R[x]["use"]["energy"] for x in ORDER), sum(R[x]["use"]["kept_energy"] for x in ORDER)
    L += [f"| all | {e:.0f} | {k:.0f} ({100*k/e:.1f}%) | | | | | | |", "",
          "Customers near the limit (0.045 to 0.055 kW in the first five days; kept from 0.05 on): "+"; ".join(f"{x} {', '.join(map(str, R[x]['use']['near']))}" for x in ORDER if R[x]["use"]["near"])+".", "",
          "## Networks", "", "Lines of the reduced network from 0.5 milliohm a phase conductor on, with two or more customers behind them. Junction lines have another shared line below them. Depth: the most shared lines above one customer.", "",
          "| feeder | network | customers | loaded buses | shared lines | junction lines | depth | cable to the first junction, mOhm | lines: customers @ mOhm |", "|---|---|---:|---:|---:|---:|---:|---:|---|"]
    for x in ORDER:
        for w, name in (("old", "original"), ("new", "**screened**")):
            v = R[x][w]
            L.append(f"| {x} | {name} | {v['n']} | {v['loaded']} | {v['shared']} | {v['junction']} | {v['depth']} | {v['trunk']} | {', '.join(f'{a} @ {b:g}' for a, b in v['lines'])} |")
    for w, name in (("old", "original"), ("new", "screened")):
        r = np.array([b for x in ORDER for _, b in R[x][w]["lines"]])
        L.append(f"| all | {name} | {sum(R[x][w]['n'] for x in ORDER)} | {sum(R[x][w]['loaded'] for x in ORDER)} | {sum(R[x][w]['shared'] for x in ORDER)} | {sum(R[x][w]['junction'] for x in ORDER)} | | | mOhm, quantiles: {q(np.quantile(r, (0, .25, .5, .75, 1)).round(2))} |")
    open(md, "w", encoding="utf-8", newline="\n").write("\n".join(L)+"\n")
    json.dump(R, open(js, "w"))
    print("\n".join(L))


if __name__ == "__main__":
    main(*sys.argv[1:])
