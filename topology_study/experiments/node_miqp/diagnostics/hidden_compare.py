"""E8 on the revised Algorithm 1 (2026-12-02): the hidden-load twins against the same evaluations without a load (arm
S, arm_S81_fix.jsonl) and against the earlier E8 rows (arm D, hidden_dev.jsonl: A1 and M1 at 10%). Per twin: the meters
(right path, behind the cabinet lines, cabinet lines found and certified, extra lines), then the load (the gate's share,
whether its path is right, its place gap and whether that is decided at m, the true place's gap, the evidence that a
load exists). Then pooled by place and share. Run from topology_study:
    python -B experiments/node_miqp/diagnostics/hidden_compare.py experiments/node_miqp/hidden_S81.jsonl [ARM]
"""
import re
import sys
from collections import defaultdict

from ptid.runs import main_cases as mc
from ptid.runs.node_study import read_rows

M = 4.6
arm = sys.argv[2] if len(sys.argv) > 2 else "S"
twins = [r for r in read_rows(sys.argv[1]) if r["feeder"].get("hidden") and arm in r["arms"]]
control = {r["feeder"]["name"]: r["arms"].get("S") for r in read_rows("experiments/node_miqp/arm_S81_fix.jsonl")}
earlier = {r["feeder"]["name"]: r["arms"].get("D") for r in read_rows("experiments/node_miqp/hidden_dev.jsonl")}


def meters(f, x):
    behind = sorted({i for rl in f.root_lines() for i in rl})
    right, n = mc.right_paths(x["tree"], f)
    rb, nb = mc.right_paths(x["tree"], f, behind)
    return dict(right=right, n=n, rb=rb, nb=nb, found=sum(x["found"]), cabs=len(x["found"]),
                cert=sum(x.get("certified", [])), extra=len(x["extra"]))


def cell(m):
    return (f"{100*m['right']/m['n']:.0f}% / {100*m['rb']/max(m['nb'], 1):.0f}%, cab {m['found']}/{m['cabs']} "
            f"c{m['cert']}, x{m['extra']}")


def num(v, fmt="{:.1f}"):
    return "-" if v is None else ("inf" if v == float("inf") else fmt.format(v))


tot = defaultdict(lambda: defaultdict(float))
print(f"| twin | share | with the load ({arm}): right / behind, cabinets, extra | without it (S) | earlier E8 (D) | "
      "path | place gap | true place's gap | evidence [bounds] |")
print("| --- | ---: | --- | --- | --- | --- | ---: | ---: | --- |")
for r in sorted(twins, key=lambda r: r["feeder"]["name"]):
    name, (place, share, kind) = r["feeder"]["name"], r["feeder"]["hidden"]
    f, x = mc.case_of(r["feeder"]), r["arms"][arm]
    base = re.sub(r"_h[a-z]+\d+[a-z]+", "", name)
    m, c, d = meters(f, x), control.get(base), earlier.get(name)
    mc_ = meters(f, c) if c else None
    s, g = x.get("source"), x.get("gate", {})
    ev = (s or {}).get("evidence") or {}
    key = (place, share)
    for k, v in m.items():
        tot[key][k] += v
    if mc_:
        for k in ("right", "n", "rb", "nb", "found", "cert", "extra"):
            tot[key]["c_"+k] += mc_[k]
    tot[key]["twins"] += 1
    tot[key]["modelled"] += bool(g.get("load"))
    on_tree = None                          # the path right on the tree's lines (a missing meter line is the tree's miss)
    if s and "source" in r:
        found = set(map(tuple, x["tree"]))
        on_tree = sorted(map(tuple, s["path"])) == sorted(tuple(g) for g in r["source"]["true_path"] if tuple(g) in found)
    if s:
        tot[key]["path"] += bool(s.get("path_right"))
        tot[key]["on_tree"] += bool(on_tree)
        tot[key]["decided"] += bool(s.get("decided"))
        tot[key]["wrong_decided"] += bool(s.get("decided")) and not on_tree
    if d:
        tot[key]["d_found"] += sum(d["found"])
        tot[key]["d_cert"] += sum(d.get("certified", []))
        tot[key]["d_cabs"] += len(d["found"])
        tot[key]["d_twins"] += 1
    path = "-" if not s else ("right" if s.get("path_right") else "right on the tree" if on_tree else "wrong")
    gap = "-" if not s else num(s.get("gap")) + (" decided" if s.get("decided") else "")
    old = "-" if not d else f"cab {sum(d['found'])}/{len(d['found'])} c{sum(d.get('certified', []))}"
    without = cell(mc_) if mc_ else "-"
    print(f"| {name.replace('main_edp_dev_', '').split('_n')[0]} | {num(g.get('share'), '{:.1%}')} | {cell(m)} | "
          f"{without} | {old} | {path} | {gap} | {num((s or {}).get('place_gap'))} | "
          f"{num(ev.get('estimate'))} [{num(ev.get('lower'))}, {num(ev.get('upper'))}] |")

print(f"\n| place | share | twins | modelled | meters right: with / without | behind: with / without | cabinet lines "
      f"found, certified: with / without | earlier E8 (D) found, certified | path right (on the tree) | place decided | "
      f"decided wrong |")
print("| --- | ---: | ---: | ---: | --- | --- | --- | --- | ---: | ---: | ---: |")
for key in sorted(tot, key=lambda k: (mc.HIDDEN_PLACES.index(k[0]), k[1])):
    t = tot[key]
    pct = lambda a, b: f"{100*t[a]/max(t[b], 1):.1f}%"
    old = f"{t['d_found']:.0f}, {t['d_cert']:.0f} of {t['d_cabs']:.0f}" if t["d_twins"] else "-"
    print(f"| {key[0]} | {key[1]:.0%} | {t['twins']:.0f} | {t['modelled']:.0f} | {pct('right', 'n')} / "
          f"{pct('c_right', 'c_n')} | {pct('rb', 'nb')} / {pct('c_rb', 'c_nb')} | {t['found']:.0f}, {t['cert']:.0f} / "
          f"{t['c_found']:.0f}, {t['c_cert']:.0f} of {t['cabs']:.0f} | {old} | {t['path']:.0f} ({t['on_tree']:.0f}) | "
          f"{t['decided']:.0f} | {t['wrong_decided']:.0f} |")
