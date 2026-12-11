"""E15 (2026-12-11; the user: "Yes, look into why"): what each probing day adds, by the days of data before it, over
the 8-day ladders (own loads, seeds 81-83) and the 5 + 1 rows (own, A, M loads). MAST kept meters before and after
each day, pooled, with cases up / same / down. Run from topology_study:
    python -B experiments/node_miqp/diagnostics/e15_day_gain.py
"""
import gzip, json
from ptid.method import mast
from ptid.method.sets import laminar
from ptid.runs import main_cases as mc
from ptid.runs.node_study import read_rows
E = 'experiments/node_miqp/'
op = lambda p: gzip.open(p, 'rt') if p.endswith('.gz') else open(p)
groups = {'s81 own': ('e15_lad_d8_81.jsonl', ['e15_lad_x_81.jsonl', 'e15_pd_x_81.jsonl.gz']),
          's82-83 own': ('e15_pd_d8_8283.jsonl', ['e15_pd_x_8283.jsonl.gz']),
          's81 own 5+1 (6-day span)': ('e15_d6_81.jsonl|e15_d6_81b.jsonl', ['e15_x5_81.jsonl', 'e15_x5_81b.jsonl']),
          's81 A 5+1': ('e15_d6_A.jsonl', ['e15_x5_A.jsonl']), 's81 M 5+1': ('e15_d6_M.jsonl', ['e15_x5_M.jsonl'])}
for g, (dp, xps) in groups.items():
    base = {r['feeder']['name']: r for p in dp.split('|') for r in read_rows(E+p)}
    acc = {}   # (passive days before this day, day index) -> [before, after, n]
    for xp in xps:
        for l in op(E+xp):
            x = json.loads(l)
            f = mc.case_of(base[x['feeder']]['feeder']); truth = [list(C) for C in f.truth()[0]]
            kept = lambda t: f.n-mast.metrics([list(C) for C in t], truth, f.n)['mast_distance'] if laminar([tuple(C) for C in t]) else 0
            span = f.hours//24
            for s, sp in x['splits'].items():
                k = int(s); prev = kept(sp['start']['tree'])
                for i, d in enumerate(sp['days']):
                    now = kept(d['tree'])
                    a = acc.setdefault((span-k, i+1), [0, 0, 0, 0, 0, 0])
                    a[0] += prev; a[1] += now; a[2] += f.n
                    a[3 if now > prev else 4 if now == prev else 5] += 1
                    prev = now
    print('\n##', g)
    for (p, i), a in sorted(acc.items()):
        print(f'  passive {p} days, probing day {i} (data before it: {p+i-1} days): {a[0]/a[2]*100:.1f}% -> {a[1]/a[2]*100:.1f}% '
              f'({(a[1]-a[0])/a[2]*100:+.1f}); cases up/same/down {a[3]}/{a[4]}/{a[5]}')
