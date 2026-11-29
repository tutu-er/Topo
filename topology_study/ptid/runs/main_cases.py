"""N11 (development): the shared main case set, one set of feeders for the paper's three results.

Purpose (the user's design, 2026-11-29): one set of feeders that shows (1) the accuracy of the identification, (2) that
the node MIQP is needed, and (3) what probing adds, instead of a different case set per result. It keeps what the
successful cases (N5, N7, N8) showed, short root lines and many parallel children at one junction, and makes the
children differ: single homes, laterals of 3 to 4 homes, and laterals with a sub-lateral.

Layout (a street cabinet near the transformer):
  PCC (bus 0) -- trunk 0.016 ohm -- cabinet (bus 1). The cabinet has `width` children, directly or behind root lines.
  Child kinds, drawn per child from the seed:
    home      (1,)     a home on its own service cable (0.015-0.025 ohm) at the parent bus             (15%)
    lateral   (k,)     a lateral cable (0.03-0.05 ohm) to a bus with k = 3-4 homes on service cables    (55%)
    split     (3, b)   a lateral cable to a bus with b = 1-2 homes on service cables and a sub-lateral  (30%)
                       (0.035-0.05 ohm) to a bus with 3 homes
  Root lines: short cables (r = 0.0025 or 0.0035 ohm, about 20 to 30 m of 240 mm2 cable; x = 0.4 r) from the cabinet
  to a bus that feeds a share of the children:
    one     one root line feeding 70% of the children;
    chain   a root line feeding 80%, and inside it a second one feeding 50% (nested lines near the root);
    control no root line (every child at the cabinet).
  For one seed and width the five feeders share the children, the cable draws, the loads and the meter errors; only
  the root lines differ.
  Truth: every group of two or more meters behind one cable: laterals (2 or more homes), sub-laterals (2 or more
  homes) and root lines. Single homes and the homes hanging at a lateral's bus are leaves.
Loads, AC power flow, hourly readings and meter errors are node_study's (the same as every N test).

Design steps on development seeds 81-82 (true evidence and builder trees only, no method run):
  1. First draw (sub-laterals of 2-3 homes on 0.02-0.035 ohm, laterals of 2-4 homes, inner chain line 45%): several
     sub-laterals had true evidence below 0 (a line no method can see), the 14-meter inner chain line about 0.
     Changed to sub-laterals of 3 homes on 0.035-0.05 ohm (the laterals' cable class), laterals of 3-4 homes, inner
     line 50%: every lateral and sub-lateral then has true evidence 7 or more (34 of 34 on seed 81, 31 of 31 on 82).
  2. Root-line r scanned from 0.002 to 0.004 ohm: the nine builders' trees almost never hold a root line (the best
     builder's tree, volt_m, 0 of 12 on seed 81; the pool at most 4 of 9 builders), at every r; true evidence 5 to
     230. r = 0.0025 and 0.0035 were chosen to cover both hard lines (evidence 5 to 15, where probing has room) and
     clear ones.

Run from topology_study:
    python -m ptid.runs.main_cases show --seeds 81            # the feeders and the true evidence of every line
    python -m ptid.runs.main_cases run --seeds 81 --workers 6 # basic (B) and proposed (D), N8's per-feeder code
    python -m ptid.runs.main_cases summary
    python -m ptid.runs.main_cases probe --seeds 81 --workers 6   # N10's equal-data probing on the proposed trees
    python -m ptid.runs.main_cases ladder                         # basic, proposed, proposed with probing
"""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from ptid.method.sets import canonical
from ptid.runs.node_study import BASE_KV, BASE_MVA, SEED, TRUNK, read_rows, write_row

HERE = Path(__file__).resolve().parents[2]/"experiments"/"node_miqp"
OUT = HERE/"main_dev.jsonl"
PROBE_OUT = HERE/"main_probe_dev.jsonl"
WIDTHS = (12, 16)
R_LEVELS = (.0025, .0035)
SHARES = dict(one=(.7,), chain=(.8, .5))
KIND_P = (.15, .55, .30)            # home, lateral, split


@dataclass(frozen=True)
class Case:
    kids: tuple                     # per cabinet child: (k,) k homes (k = 1: one home), or (a, b) a split lateral
    roots: tuple = ()               # ((child indices, r ohm, parent root index or -1 for the cabinet), ...)
    label: str = ""
    seed: int = 0
    hours: int = 192
    excitation: float = .32
    load_kw: float = 1.5
    v_noise: float = 5e-4
    shared: tuple = ()              # node_study's interface: no hidden segment here
    r_shared: float = 0.

    @property
    def n(self):
        return sum(sum(k) for k in self.kids)

    @property
    def blocks(self):               # node_study.Meters seeds its gains with (seed, blocks, per)
        return len(self.kids)

    @property
    def per(self):
        return 0

    @property
    def name(self):
        return f"main_{self.label}_n{self.n}_s{self.seed}"

    def kid_meters(self):
        out, i = [], 0
        for k in self.kids:
            out.append(tuple(range(i, i+sum(k))))
            i += sum(k)
        return out

    def root_lines(self):
        km = self.kid_meters()
        return [tuple(sorted(i for j in kids for i in km[j])) for kids, _, _ in self.roots]

    def truth(self):
        """(true groupings, the same without the root lines, None): node_study.truth's form."""
        km = self.kid_meters()
        laterals = [m for m in km if len(m) >= 2]
        subs = [m[:k[0]] for k, m in zip(self.kids, km) if len(k) == 2 and k[0] >= 2]
        flat = canonical([*laterals, *subs])
        return canonical([*flat, *self.root_lines()]), flat, None

    def parent(self, j):
        """The bus feeding child j: the deepest root line holding it, else the cabinet (bus 1)."""
        inside = [k for k, (kids, _, _) in enumerate(self.roots) if j in kids]
        return 200+min(inside, key=lambda k: len(self.roots[k][0])) if inside else 1

    def network(self):
        """The circuit for physics.power_flow and the meter bus labels. Cable draws depend on the children and the
        seed only, so the five feeders of a seed and width share them."""
        rng = np.random.default_rng([SEED, 12, len(self.kids), self.n, self.seed])
        labels = list(range(1000, 1000+self.n))
        lines = []

        def edge(a, b, r, x=None):
            lines.append(dict(from_bus=a, to_bus=b, r_ohm=float(r), x_ohm=float(.4*r if x is None else x),
                              status=True))
        edge(0, 1, TRUNK[0], TRUNK[1])
        for k, (_, r, parent) in enumerate(self.roots):
            edge(1 if parent < 0 else 200+parent, 200+k, r)
        for j, (kind, meters) in enumerate(zip(self.kids, self.kid_meters())):
            lat, sub = rng.uniform(.03, .05), rng.uniform(.035, .05)
            service = rng.uniform(.015, .025, len(meters))
            if kind == (1,):
                edge(self.parent(j), labels[meters[0]], service[0])
                continue
            edge(self.parent(j), 100+j, lat)
            a = kind[0] if len(kind) == 2 else 0
            if a:
                edge(100+j, 300+j, sub)
            for t, i in enumerate(meters):
                edge(300+j if t < a else 100+j, labels[i], service[t])
        buses = sorted({e[k] for e in lines for k in ("from_bus", "to_bus")})
        return dict(root_bus=0, buses=[dict(bus_id=b) for b in buses], branches=lines, base_kv=BASE_KV,
                    base_mva=BASE_MVA), labels


def draw_kids(width, seed):
    rng = np.random.default_rng([SEED, 11, width, seed])
    kids = []
    for _ in range(width):
        u = rng.random()
        if u < KIND_P[0]:
            kids.append((1,))
        elif u < KIND_P[0]+KIND_P[1]:
            kids.append((int(rng.integers(3, 5)),))
        else:
            kids.append((3, int(rng.integers(1, 3))))
    return tuple(kids)


def make(width, kind, r, seed):
    """One feeder: kind 'control', 'one' or 'chain'; r the root lines' resistance."""
    kids = draw_kids(width, seed)
    if kind == "control":
        return Case(kids=kids, label=f"w{width}_control", seed=seed)
    perm = [int(j) for j in np.random.default_rng([SEED, 13, width, seed]).permutation(width)]
    shares = SHARES[kind]
    outer = tuple(sorted(perm[:round(shares[0]*width)]))
    roots = [(outer, float(r), -1)]
    if len(shares) > 1:
        roots.append((tuple(sorted(perm[:round(shares[1]*width)])), float(r), 0))
    return Case(kids=kids, roots=tuple(roots), label=f"w{width}_{kind}_r{r:g}", seed=seed)


def instances(seeds, widths=WIDTHS, r_levels=R_LEVELS):
    for seed in seeds:
        for w in widths:
            yield make(w, "control", 0., seed)
            for kind in ("one", "chain"):
                for r in r_levels:
                    yield make(w, kind, r, seed)


# ------------------------------------------------------------------ show: the feeders and the true evidence
def evidence(f):
    """H(true tree without the line) - H(true tree), per true line: the most any method could see."""
    from ptid.runs.node_study import Simulator, model_of, score
    model, _ = model_of(Simulator(f).history())
    true, _, _ = f.truth()
    h = score(model, true)
    return {C: score(model, [D for D in true if D != C])-h for C in true}


def show(args):
    for f in instances(args.seeds):
        ev = evidence(f)
        roots = f.root_lines()
        kids = " ".join("".join(map(str, k)) for k in f.kids)
        print(f"{f.name}: {f.n} meters, children {kids}")
        for rl in roots:
            print(f"   root line of {len(rl)} meters ({len(rl)/f.n:.0%}): evidence {ev[rl]:.1f}")
        rest = sorted((ev[C], len(C)) for C in ev if C not in roots)
        print(f"   other lines {len(rest)}: evidence min {rest[0][0]:.1f}, below 4.6: "
              f"{sum(e < 4.6 for e, _ in rest)}" if rest else "   no other lines")


# ------------------------------------------------------------------ run and summary
def run(args):
    from ptid.runs.node_roots_e2e import one
    out = Path(args.out)
    done = {r["feeder"]["name"] for r in read_rows(out)}
    todo = [f for f in instances(args.seeds) if f.name not in done][:args.limit or None]
    print(f"{len(todo)} feeders to run ({len(done)} done) -> {out}", flush=True)
    with ProcessPoolExecutor(args.workers) as pool:
        jobs = {pool.submit(one, f): f for f in todo}
        for job in as_completed(jobs):
            row = job.result()
            write_row(out, row)
            B, D = row["arms"]["B"], row["arms"]["D"]
            print(f"{row['feeder']['name']}: evidence {[round(x['evidence'], 1) for x in row['roots']]}; "
                  f"B {B['found']} F1 {B['f1']:.3f}; D {D['found']} {D['node_labels']} F1 {D['f1']:.3f} "
                  f"extra {len(D['extra'])}; {row['seconds']/60:.0f} min", flush=True)


def summary(args):
    rows = read_rows(args.out)
    lines = [(r, i, x) for r in rows for i, x in enumerate(r["roots"]) if x["evidence"] > 0]
    pct = lambda xs: f"{sum(xs)}/{len(xs)} ({100*np.mean(xs):.0f}%)" if xs else "-"
    print(f"{len(rows)} feeders, {len(lines)} root lines with positive true evidence\n")
    print("| group | lines | best builder's tree | builder pool | basic (B) found | proposed (D) found | "
          "D certified (node flip test) |")
    print("| --- | ---: | ---: | ---: | ---: | ---: | ---: |")
    groups = {"all": lines}
    for w in sorted({r["feeder"]["label"].split("_")[0] for r in rows}):
        groups[w] = [x for x in lines if x[0]["feeder"]["label"].startswith(w+"_")]
    for k in ("one", "chain"):
        groups[k] = [x for x in lines if f"_{k}_" in x[0]["feeder"]["label"]]
    for title, g in groups.items():
        print(f"| {title} | {len(g)} | {pct(['volt_m' in x['builders'] for _, _, x in g])} | "
              f"{pct([x['in_pool'] for _, _, x in g])} | {pct([r['arms']['B']['found'][i] for r, i, _ in g])} | "
              f"{pct([r['arms']['D']['found'][i] for r, i, _ in g])} | "
              f"{pct([r['arms']['D']['node_labels'][i] == 'decided' for r, i, _ in g])} |")
    b_only = sum(r["arms"]["B"]["found"][i] and not r["arms"]["D"]["found"][i] for r, i, _ in lines)
    d_only = sum(r["arms"]["D"]["found"][i] and not r["arms"]["B"]["found"][i] for r, i, _ in lines)
    print(f"\nFound by one arm only: D {d_only}, B {b_only}")
    print("\n| arm | mean F1 (all lines) | extra lines | decided wrong (pool labels) | extra lines over half the "
          "meters decided by the node flip test | lines in control trees |")
    print("| --- | ---: | ---: | ---: | ---: | ---: |")
    ctl = [r for r in rows if not r["roots"]]
    f1 = {k: np.mean([r["builder_f1"][k] for r in rows]) for k in rows[0]["builder_f1"]}
    best = max(f1, key=f1.get)
    print(f"| best builder's tree ({best}) | {f1[best]:.3f} | {sum(r['builder_extra'][best] for r in rows)} | - | - | "
          f"{sum(r['builder_extra'][best] for r in ctl)} extra |")
    for a in ("B", "D"):
        print(f"| {a} | {np.mean([r['arms'][a]['f1'] for r in rows]):.3f} | "
              f"{sum(len(r['arms'][a]['extra']) for r in rows)} | {sum(r['arms'][a]['decided_wrong'] for r in rows)} | "
              f"{sum(r['arms'][a].get('extra_node_decided', 0) for r in rows) if a == 'D' else '-'} | "
              f"{sum(len(r['arms'][a]['tree']) for r in ctl)} (true {sum(len(r['arms'][a]['tree'])-len(r['arms'][a]['extra']) for r in ctl)}) |")


def probe(args):
    """N10's equal-data comparison (8 + 0 against (8 - k) + k probing days) on each feeder, from the proposed tree of
    the run above (node_probe2.one, unchanged)."""
    from ptid.runs import node_probe2
    base = {r["feeder"]["name"]: r for r in read_rows(args.out)}
    out = Path(args.probe_out)
    done = {r["feeder"] for r in read_rows(out)}
    todo = [f for f in instances(args.seeds) if f.name in base and f.name not in done][:args.limit or None]
    print(f"{len(todo)} feeders to probe ({len(done)} done) -> {out}", flush=True)
    with ProcessPoolExecutor(args.workers) as pool:
        jobs = {pool.submit(node_probe2.one, f, base[f.name]["arms"]["D"]["tree"], args.splits): f for f in todo}
        for job in as_completed(jobs):
            row = job.result()
            write_row(out, row)
            fin = lambda x: f"{x['found']}/{x['certified']} w{x['wrong']} miss{x['missing_laterals']}"
            print(f"{row['feeder']}: 8+0 {fin(row['proposed'])}, finished {fin(row['proposed_finished'])}; "
                  + "; ".join(f"{8-int(k)}+{k} {fin(v['days'][-1])} {sum(d['cost'] for d in v['days']):.0f}CNY"
                              for k, v in row["splits"].items()) + f"; {row['seconds']/60:.0f} min", flush=True)


def ladder(args):
    from ptid.runs import node_probe2
    node_probe2.summary(argparse.Namespace(out=args.probe_out, confirm=args.out))


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("command", choices=("show", "run", "summary", "probe", "ladder"))
    p.add_argument("--out", default=str(OUT))
    p.add_argument("--probe-out", default=str(PROBE_OUT))
    p.add_argument("--splits", type=lambda s: tuple(int(x) for x in s.split(",")), default=(1, 2, 3))
    p.add_argument("--seeds", type=lambda s: tuple(int(x) for x in s.split(",")), default=(81,))
    p.add_argument("--workers", type=int, default=6)
    p.add_argument("--limit", type=int, default=0)
    args = p.parse_args()
    {"show": show, "run": run, "summary": summary, "probe": probe, "ladder": ladder}[args.command](args)


if __name__ == "__main__":
    main()
