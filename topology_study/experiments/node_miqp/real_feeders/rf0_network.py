"""RF0.1: the networks, derived a second time from the raw tables and compared with the case code (PLAN_RF.md, section 2).

Independent rule: for every cable below the feeder's head, the set of customers that it feeds. Cables with the same set are in series and
are one line; its resistance is their sum. A line that feeds all customers is the trunk, one that feeds a single customer belongs to
that customer's service. This must give the same lines and impedances as edp_feeder.spec before any line is dropped.
Writes RFX/network.json; prints the inventory."""

from __future__ import annotations

import collections
import json
import re

import rf_cases as C
from rf_model import MIRROR

NAME = dict(F397="39_7", F34="37_1", F95="47_1", F83="45_1", F36="37_4", F100="48_3", F101="48_4")


def raw(head, pcc):
    """{frozenset of customers: [r, x, metres, cables]} below the head, straight from the OpenDSS tables."""
    from ptid.cases import edp_feeder as E
    text = lambda f: (E.RUN/f).read_text(errors="replace").splitlines()
    code = {}
    whole = "\n".join(x for x in text("linecode.txt") if not x.strip().startswith("!"))
    for b in whole.split("New LineCode.")[1:]:
        num = lambda key: float(re.search(key+r"\s*=\s*\[\s*([-\d.eE+]+)", b, re.I).group(1))
        code[b.split()[0]] = (num("rmatrix"), num("xmatrix"))
    near, count = collections.defaultdict(list), 0
    for file in ("Line_indexed_check.txt", "fuse_indexed.txt"):
        for s in text(file):
            s = s.strip()
            if not s.lower().startswith("new line."):
                continue
            w = dict(re.findall(r"(\w+)=(\S+)", s))
            w = {k.lower(): v for k, v in w.items()}
            a, b = w["bus1"].split(".")[0], w["bus2"].split(".")[0]
            assert w["units"].lower() == "m"
            m = float(w["length"])
            z = (code[w["linecode"]][0]*m/1e3, code[w["linecode"]][1]*m/1e3, m, 1)
            near[a].append((b, z))
            near[b].append((a, z))
    lv = {x.split(".")[0] for s in text("Transformer_ind.txt") for x in re.findall(r"Buses=\[\S+\s+([^\]\s]+)", s)}
    at = collections.defaultdict(list)
    for s in text("Load_indexed.txt"):
        w = re.search(r"New Load\.(\S+).*?Bus1=([^.\s]+)", s, re.I)
        if w:
            at[w.group(2)].append(w.group(1))
    parent, order = {head: pcc}, [head]
    for u in order:
        for v, _ in near[u]:
            if v not in parent and v != pcc and v not in lv:
                parent[v] = u
                order.append(v)
    below, out, edges = {u: set(at.get(u, ())) for u in order}, {}, 0
    for u in reversed(order[1:]):
        below[parent[u]] |= below[u]
    for u in order[1:]:
        z = [z for v, z in near[u] if v == parent[u]]
        assert len(z) == 1, "parallel cables"
        edges += 1
        if below[u]:
            q = out.setdefault(frozenset(below[u]), [0., 0., 0., 0])
            for i in range(4):
                q[i] += z[0][i]
    loaded = sum(1 for u in order if at.get(u))
    metres = {v: z[2] for u in order for v, z in near[u] if parent.get(v) == u}
    tree = [[u, parent[u] if i else None, metres[u] if i else 0., len(at.get(u, ()))] for i, u in enumerate(order)]
    return out, below[head], dict(buses=len(order), cables=edges, loaded_buses=loaded, tree=tree)


def case_lines(x, ohm):
    """The case code's lines as {frozenset of customers: (r, x)} and its dropped ones, at a threshold."""
    from ptid.cases import edp_feeder as E
    f = C.make(x, 0, 8, 0, ohm)
    who = [c[0] for c in E.customers(f.feeder)]
    sp, km = E.spec(f.feeder), f.kid_meters()
    lines = {}
    for inside, a, b, _ in sp["roots"]:
        lines[frozenset(who[i] for j in inside for i in km[j])] = E.path(f.feeder, a, b)[:2]
    for j, (bus, junction) in enumerate(sp["kids"]):
        if f.kept(j) and len(km[j]) >= 2:
            lines[frozenset(who[i] for i in km[j])] = E.path(f.feeder, junction, bus)[:2]
    truth = {frozenset(who[i] for i in t) for t in f.truth()[0]}
    single = [E.path(f.feeder, junction, bus)[0] for j, (bus, junction) in enumerate(sp["kids"]) if len(km[j]) == 1]
    return f, who, lines, truth, single


def depth_of(sets, s):
    return 1+sum(1 for t in sets if t > s)


def main():
    from ptid.cases import edp_feeder as E
    out = {}
    for x, name in NAME.items():
        lines, everyone, size = raw(E.FEEDERS[name]["head"], E.FEEDERS[name]["pcc"]) if name in E.FEEDERS else (None, None, None)
        if lines is None:
            C.make(x, 0, 8, 0)                                  # registers the feeder
            lines, everyone, size = raw(E.FEEDERS[name]["head"], E.FEEDERS[name]["pcc"])
        size.pop("tree")                                      # for rf5_case.py
        shared = {s: v for s, v in lines.items() if 2 <= len(s) < len(everyone)}
        rows, res = [], {}
        for ohm in (C.OLD, C.NEW):
            f, who, got, truth, single = case_lines(x, ohm)
            assert set(who) == everyone and len(who) == f.n
            want = {s: v for s, v in shared.items() if v[0] >= ohm}
            assert set(want) == set(got) == truth, (x, ohm, "lines differ")
            assert all(abs(want[s][i]-got[s][i]) < 1e-12 for s in want for i in (0, 1)), (x, ohm, "impedances differ")
            res[ohm] = got
        pos = {c: i for i, c in enumerate(who)}
        for s, v in sorted(shared.items(), key=lambda t: (-len(t[0]), -t[1][0])):
            inner = [t for t in shared if t < s]
            direct = len(s)-len(frozenset().union(*inner)) if inner else len(s)
            rows.append(dict(customers=len(s), r=1e3*v[0], x=1e3*v[1], metres=v[2], cables=v[3], depth=depth_of(shared, s),
                             kind="junction" if inner else "end", direct=direct, at_1mohm=s in res[C.OLD], at_half=s in res[C.NEW],
                             meters=sorted(pos[c] for c in s)))
        out[x] = dict(size, customers=len(everyone), shared=len(shared), trunk_customers=len(everyone), lines=rows,
                      single_customer_lines=sum(1 for s in lines if len(s) == 1), single_r=[1e3*v for v in single])
        print(f"\n{x}: {len(everyone)} customers at {size['loaded_buses']} of {size['buses']} buses, {size['cables']} cables; shared lines {len(shared)}, "
              f"of them >= 1 milliohm {len(res[C.OLD])}, >= 0.5 milliohm {len(res[C.NEW])}; the case code agrees at both thresholds")
        print("  customers  directly there  depth  kind      r mOhm   x mOhm   metres  1.0  0.5")
        for q in rows:
            print(f"  {q['customers']:9d} {q['direct']:15d} {q['depth']:6d}  {q['kind']:8s} {q['r']:7.3f} {q['x']:8.3f} {q['metres']:8.1f}  "
                  f"{'in ' if q['at_1mohm'] else 'out'}  {'in' if q['at_half'] else 'out'}")
    (MIRROR/"RFX"/"network.json").write_text(json.dumps(out, indent=0))


if __name__ == "__main__":
    main()
