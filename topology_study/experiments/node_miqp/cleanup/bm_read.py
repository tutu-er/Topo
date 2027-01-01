"""The readings of BMK81 (PLAN_BMK81.md) and BMK8286 (PLAN_BMK8286.md), written before any result of each: PROP (CLN81, CLN8286) against RAND-H, RAND-F, EXC with the same new settings.
    python -B bm_read.py RUNS PAPER OUT.json [--seeds 81|8286|all] [--rehearse]     --seeds: 81 is the default;     --rehearse: the stored old-settings days in place of the new ones"""
import json
import sys
from collections import Counter
from pathlib import Path
from statistics import median

import cl_read
import collect as C
import lib as L
import plan
import readout as R

RULES = {"RAND-H": 5, "RAND-F": 2, "EXC": 1}
WORSE = 3.                                    # meters: a benchmark this much better than PROP in all 16 cases is looked at first


def benchmarks(runs, rehearse, seeds=(81,)):
    out = []
    for s, x in ((s, x) for s in seeds for x in plan.MAIN):
        g = "81" if s == 81 else "8286"
        D = Path(runs)/("P13/P13S"+("81" if s == 81 else "82to86") if rehearse else "PIPE/BMK"+g)
        if not rehearse and not (D/"PASSED").exists():
            raise SystemExit(f"NOT READY: BMK{g} has not passed")
        for k in (0, 1):
            c = plan.name(x, s, k)
            for rule, n in RULES.items():
                for rep in range(1, n+1):
                    J = D/"jobs"/f"{rule}{rep}_{plan.short(c)}"
                    r, = R.rows(J/"day.jsonl")
                    b = r["splits"]["1"]["baseline"]
                    assert (r["feeder"], b["rule"], b["rep"]) == (c, rule, rep), J
                    cap = {round(h["baseline"]["cap_kw"], 6) for h in r["splits"]["1"]["days"][0]["hourly"] if "baseline" in h}
                    assert len(cap) == 1, J
                    q = C.dual(R.load(J/"end.json")[c], c, "5+1", rule, rep, day=r["splits"]["1"]["days"][0])
                    q.update(C.economics(r, cap.pop()), r_S=r["splits"]["1"]["days"][0]["settled"]/b["plan_cny"])
                    q["most"] = max((len(h["order"]) for h in r["splits"]["1"]["days"][0]["hourly"] if h.get("order")), default=0)
                    out.append(q)
    return out


def main(runs, paper, out, *flags):
    C.RUNS, C.measures, old = runs, cl_read.tolerant, "--rehearse" in flags
    which = flags[flags.index("--seeds")+1] if "--seeds" in flags else "81"
    seeds = {"81": [81], "8286": [*range(82, 87)], "all": [*range(81, 87)]}[which]
    stored = L.load(paper)
    raw = benchmarks(runs, old, seeds)
    X = {"NOORD": L.pick(stored, "5+1", "NOORD", seeds=seeds), **{r: L.pick(raw, "5+1", r) for r in RULES},
         "PROP": L.pick(stored, "5+1", "PROP", seeds=seeds) if old else {**(cl_read.days(runs, "CLN81", "new", 3) if 81 in seeds else {}), **(cl_read.days(runs, "CLN8286", "new", 3, range(82, 87)) if 86 in seeds else {})}}
    assert all(sorted(Y) == sorted(X["PROP"]) and len(Y) == 16*len(seeds) for Y in X.values())
    gate = {}
    for part in L.SETS:
        Z = {k: {c: r for c, r in Y.items() if part == "A+M" or r["set"] == part} for k, Y in X.items()}
        print(f"\n{part} | MAST % | misplaced | right path % | behind cabinets % | F1 | cabinet lines | false lines | certified | false cert. | settled CNY | spend ratio: median, least, below 0.95 | "
              "most customers | solves stopped |")
        for k, Y in Z.items():
            t, S = L.total(Y), [q["r_S"] for q in raw if q["method"] == k and q["case"] in Y]
            gate[part, k] = median(S) if S else None
            money = f"{t['settled']:.0f} | "+(f"{median(S):.3f}, {min(S):.3f}, {sum(s < .95 for s in S)}/{len(S)}" if S else "") if k != "NOORD" else "0 |"
            most = max((q.get("most", 0) for r in Y.values() for q in r["all"]), default=0)
            print(f"| {k} | {t['mast']:.2f} | {t['n']-t['kept']:.1f}/{t['n']:.0f} | {t['path']:.2f} | {t['behind']:.2f} | {t['F1']:.3f} | {t['cab']:.1f}/{t['cabs']:.0f} | {t['false']:.1f} | "
                  f"{t['certified']:.1f} | {t['false_cert']:.1f} | {money} | {most} | {t['stopped']:.1f}/{t['miqps']:.1f} |")
        for k in ("NOORD", *RULES):
            print(f"  PROP less {k}: {L.show(L.pair(Z['PROP'], Z[k]))}")
        for k in RULES:                       # the comparison again on the cases whose spending matched
            ok = {c for c in Z[k] if sum(q["r_S"] for q in Z[k][c]["all"])/len(Z[k][c]["all"]) >= .95}
            print(f"  the same, spend matched, {k}: {L.show(L.pair({c: Z['PROP'][c] for c in ok}, {c: Z[k][c] for c in ok}))}" if ok else f"  {k}: no case matched")
    print("\nwhy benchmark orders stopped, all hours:", {k: dict(sum((Counter(q["stop"]) for q in raw if q["method"] == k), Counter())) for k in RULES})
    lost = lambda r: r["n"]-r["kept"]
    print("\ncase | meters misplaced:", ", ".join(X))
    for c in sorted(X["PROP"]):
        print(plan.short(c), "|", *(f"{lost(Y[c]):.1f}" for Y in X.values()))
    met = {k: gate["A+M", k] >= .95 for k in ("RAND-H", "RAND-F")}
    tot = {k: sum(map(lost, Y.values())) for k, Y in X.items()}
    ahead = [k for k in RULES if tot[k] <= tot["PROP"]-WORSE]
    print("\nSPEND MATCHED (median ratio at least 0.95):", met)
    print("READING:", "look at the causes first: "+", ".join(ahead) if ahead else ("seeds 82-86 are worth asking for" if which == "81" else "no benchmark ahead; the differences by the plan's rule") if all(met.values()) else "spending is not matched: tell the user")
    Path(out).write_text(json.dumps(dict(met=met, misplaced=tot, ahead=ahead, records={k: Y for k, Y in X.items()})))


if __name__ == "__main__":
    main(*sys.argv[1:])
