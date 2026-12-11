"""Do two runs hold the same cases? (2026-12-11, phase L's gate; phase K's settings were checked this way.) Rows of
main_cases run (Algorithm 1: every field of row["feeder"], the budget, p_s, limits, load_modelled, the builders' trees
and the cabinet lines must agree) or of day_replay (a rung: the feeder, the budget, the switches, and per split the
case's hours, its power factors and the start's hours must agree). Rows are matched by feeder name; NEW must hold
every case of BASE it names (and no other). Prints each field that differs and exits 1 when anything differs.
Run from topology_study:
    python -B experiments/node_miqp/diagnostics/same_cases.py BASE_ROWS[,BASE_ROWS...] NEW_ROWS[,NEW_ROWS...] [--subset]
--subset: NEW may hold fewer cases than BASE (only the cases NEW holds are compared)."""
import json
import sys
from collections import Counter

ALG1 = ("budget", "p_s", "limits", "load_modelled", "builder_trees", "builder_f1", "builder_extra", "roots")


def load(paths):
    out = {}
    for p in paths.split(","):
        for line in open(p):
            r = json.loads(line)
            name = r["feeder"]["name"] if isinstance(r.get("feeder"), dict) else r.get("feeder")
            if name and ("arms" in r or "splits" in r):
                out[name] = r
    return out


def fields(r):
    if "arms" in r:
        f = {"feeder." + k: v for k, v in r["feeder"].items()}
        f.update({k: r.get(k) for k in ALG1})
        return f
    f = {"budget": r.get("budget"), "switches": r.get("switches")}
    for k, s in (r.get("splits") or {}).items():
        f.update({f"split{k}.hours": s.get("hours"), f"split{k}.pf": s.get("pf"),
                  f"split{k}.start.hours": (s.get("start") or {}).get("hours")})
    return f


base, new = load(sys.argv[1]), load(sys.argv[2])
subset = "--subset" in sys.argv
names = set(new) if subset else set(base) | set(new)
missing = sorted(names - set(base)) + ([] if subset else sorted(set(base) - set(new)))
diff, example = Counter(), {}
for name in sorted(names & set(base) & set(new)):
    a, b = fields(base[name]), fields(new[name])
    if ("arms" in base[name]) != ("arms" in new[name]):
        diff["row kind"] += 1
        continue
    for k in sorted(set(a) | set(b)):
        if a.get(k) != b.get(k):
            diff[k] += 1
            example.setdefault(k, (name, str(a.get(k))[:160], str(b.get(k))[:160]))
print(f"same_cases: base {len(base)} cases, new {len(new)}, compared {len(names & set(base) & set(new))}")
for name in missing:
    print(f"  case in one run only: {name}")
for k, c in diff.most_common():
    print(f"  {k} differs on {c} cases, e.g. {example.get(k, ('', '', ''))[0]}: base {example.get(k, ('', '', ''))[1]} | new {example.get(k, ('', '', ''))[2]}")
ok = not missing and not diff
print("same_cases: " + ("SAME" if ok else "DIFFERENT"))
sys.exit(0 if ok else 1)
