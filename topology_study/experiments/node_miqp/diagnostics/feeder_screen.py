"""E15: screen every LV feeder of the EDP dataset for the main cases' structure (the user, 2026-12-06: "seek if there
are any real world cases like we constructed (A and M, short root lines)").

Each feeder (a line leaving a transformer's LV bus, traced through closed lines and fuses, as ptid.cases.edp_feeder) is
reduced as the case note reduces 39_7: root, loaded buses, junctions with two or more loaded branches; unloaded series
paths summed, unloaded spurs dropped. Every reduced line with 2 to n-1 customers below is a true group line, with its
phase conductor's resistance. Classes:
  cabinet line   a group line of 1 to 5 milliohm holding at least 30% of the feeder's customers (A1: one line, 75%;
                 A2s: 75% and 50% nested; A2p: 40% and 35% side by side; the main cases' cables 2.5 milliohm)
  ill line       a group line below 1 milliohm (cannot be seen; F397's three 1 m bus cables are such lines)
Flags: the 33 real feeders already used (outputs/.../eulv/inputs) and the Stage M transformers (reserved, not used
without the user's word). Writes figures/../e15_feeder_screen.csv and prints the feeders with 40-80 customers and at
least one cabinet line. Run from topology_study:
    python -B experiments/node_miqp/diagnostics/feeder_screen.py
"""
import collections
import csv
import re
from pathlib import Path

from ptid.cases import edp_feeder as E
from ptid.cases.edp import stage_m_transformers
from ptid.cases.paths import REAL

OUT = Path(__file__).resolve().parents[1]/"e15_feeder_screen.csv"


def network():
    adj = collections.defaultdict(list)
    for file in ("Line_indexed_check.txt", "fuse_indexed.txt"):
        for s in E._lines(file):
            m = E.ELEMENT.search(s)
            if m:
                r = E.linecodes()[m.group(4)][0]*float(m.group(5))/1000.
                adj[m.group(2)].append((m.group(3), r, m.group(1)))
                adj[m.group(3)].append((m.group(2), r, m.group(1)))
    tx = {}
    for s in E._lines("Transformer_ind.txt"):
        m = re.search(r"Transformer\.(\S+).*?Buses=\[\S+\s+([^.\]\s]+)", s)
        if m:
            tx[m.group(2)] = m.group(1).upper()
    at = collections.Counter()
    phase3 = collections.Counter()
    for s in E._lines("Load_indexed.txt"):
        m = re.search(r"Load\.\S+.*?Bus1=([^.\s]+)(\S*)", s, re.I)
        if m:
            at[m.group(1)] += 1
            phase3[m.group(1)] += m.group(2).count(".") >= 4
    return adj, tx, at, phase3


def reduce(head, lv, adj, tx, at):
    """Group lines of the feeder below `head`: [(customers below, milliohm, the bus it feeds)], the customer count, the
    buses, and each bus's parent."""
    parent, r_in, order = {head: lv}, {head: 0.}, [head]
    for u in order:
        for v, r, _ in adj[u]:
            if v not in parent and v != lv and v not in tx:
                parent[v], r_in[v] = u, r
                order.append(v)
    kids = collections.defaultdict(list)
    for v in order[1:]:
        kids[parent[v]].append(v)
    down = {}
    for v in reversed(order):
        down[v] = at.get(v, 0)+sum(down[c] for c in kids[v])
    n = down[head]
    keep = {v for v in order if at.get(v) or sum(1 for c in kids[v] if down[c]) >= 2}
    lines = []
    for v in order[1:]:
        if v not in keep or not down[v]:
            continue
        r, u = r_in[v], parent[v]               # sum up to the nearest kept ancestor (or the head)
        while u not in keep and u != head:
            r, u = r+r_in[u], parent[u]
        if 1 < down[v] < n:
            lines.append((down[v], 1e3*r, v))
    return lines, n, len(order), parent


def main():
    adj, tx, at, phase3 = network()
    reserved = stage_m_transformers()
    used = {re.match(r"eulv_(td\d+)_(feeder\d+)", f.stem).groups() for f in REAL.glob("*.pkl")}
    rows = []
    for lv, t in sorted(tx.items()):
        for head, r0, name in adj[lv]:
            if head in tx or not name.lower().startswith("feeder"):
                continue
            lines, n, buses, parent = reduce(head, lv, adj, tx, at)
            if n < 2:
                continue
            cab = sorted(((c, mo, v) for c, mo, v in lines if 1. <= mo <= 5. and c >= .3*n), reverse=True)
            ill = sorted(((c, mo) for c, mo, _ in lines if mo < 1.), reverse=True)

            def above(v, w):                    # w lies below v
                while w in parent:
                    if w == v:
                        return True
                    w = parent[w]
                return False
            shape = ("one" if len(cab) == 1 else "series" if all(above(cab[0][2], x[2]) for x in cab[1:])
                     else "side by side") if cab else ""
            rows.append(dict(transformer=t, feeder=name, head=head, customers=n, buses=buses, group_lines=len(lines),
                             cabinet_lines=len(cab), shape=shape, cabinet=";".join(f"{c}@{mo:.2f}" for c, mo, _ in cab),
                             ill_lines=len(ill), ill=";".join(f"{c}@{mo:.2f}" for c, mo in ill),
                             stage_m=t in reserved, used=(t.lower(), name.lower()) in used))
    with OUT.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print(f"{len(rows)} feeders with customers -> {OUT.name}")
    pick = [r for r in rows if 40 <= r["customers"] <= 80 and r["cabinet_lines"]]
    print(f"{len(pick)} with 40-80 customers and a cabinet line (1-5 milliohm, >= 30% of customers); "
          f"{sum(not r['ill_lines'] for r in pick)} of them without ill lines\n")
    print("| transformer | feeder | customers | cabinet lines (customers @ milliohm) | shape | ill lines (< 1 milliohm) | "
          "Stage M | used |")
    print("| --- | --- | ---: | --- | --- | --- | --- | --- |")
    for r in sorted(pick, key=lambda r: (r["ill_lines"], -r["cabinet_lines"], r["customers"])):
        print(f"| {r['transformer']} | {r['feeder']} | {r['customers']} | {r['cabinet']} | {r['shape']} | {r['ill'] or '-'} | "
              f"{'yes' if r['stage_m'] else ''} | {'yes' if r['used'] else ''} |")


if __name__ == "__main__":
    main()
