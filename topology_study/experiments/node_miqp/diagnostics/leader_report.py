"""The leader question's report (phaseP/LEADER_SWAP_CHECK.md) from leader_fixed.py's JSON (read only). Run from
topology_study: python -B experiments/node_miqp/diagnostics/leader_report.py OUT.json"""
import json
import sys

R = json.load(open(sys.argv[1]))
RULES = ("VAL", "VAS", "VAS-M")


def short(c):
    p = c.split("_")
    return f"{p[3]}_{p[4]} {p[6]}"


bad = {c: (r["err_new"], r["err_prev"]) for c, r in R.items() if r["err_new"] > 0.01 or r["err_prev"] > 0.01
       or not r["logged_final_ok"]}
ms = sorted({r["m"] for r in R.values()})
print("# The previous leader's root swap on fixed day data: VAL, VAS and VAS-M (48 VAS day ends, seeds 81-83, 5 + 1)\n")
print(f"Rebuilt day data: the new tree's and the refined leader's H match the logged values (within 0.01) and VAS's "
      f"final tree is the logged one in {len(R)-len(bad)} of {len(R)} cases" + (f"; not in {bad}" if bad else "") +
      f". m = {ms}; the leader's polish margin {sorted({r['prev_polish'] for r in R.values()})}.\n")
ch = [c for c in R if R[c]["changed"]]
print(f"The root swap changed the previous leader in {len(ch)} of {len(R)} cases.\n")
print("| case | H original leader | H swapped leader | fall in H | reaches m? | H new tree | new tree beats original "
      "by | swapped = new tree? | VAL's polish moves |")
print("| --- | ---: | ---: | ---: | --- | ---: | ---: | --- | ---: |")
for c in ch:
    r = R[c]
    print(f"| {short(c)} | {r['h_orig']:.3f} | {r['h_swapped']:.3f} | {r['fall']:.3f} | "
          f"{'yes' if r['fall'] >= r['m'] else 'no'} | {r['h_new']:.3f} | {r['h_orig']-r['h_new']:.3f} | "
          f"{'yes' if r['swapped_is_new'] else 'no'} | {r['polish_val']} |")
print("\nThe day's final tree in these cases (MAST: meters kept of all; cabinet lines exact of the case's):\n")
print("| case | VAL: MAST | VAL: cabinet lines | VAL: false lines | VAS: MAST | VAS: cabinet lines | VAS: false lines "
      "| VAS-M: MAST | VAS-M: cabinet lines | VAS-M: false lines |")
print("| --- | --- | --- | ---: | --- | --- | ---: | --- | --- | ---: |")
for c in ch:
    row = [short(c)]
    for k in RULES:
        m = R[c]["meas"][k]
        row += [f"{m['kept']} / {m['n']}", f"{m['cabs']} of {m['ncab']}", str(m["false"])]
    print("| " + " | ".join(row) + " |")
print("\nAll 48 cases (only the 5 above differ between the rules):\n")
print("| rule | MAST % (kept / meters) | right paths % | behind cabinets % | cabinet lines exact | false lines | exact "
      "trees |")
print("| --- | --- | ---: | ---: | --- | ---: | ---: |")
for k in RULES:
    t = {x: sum(R[c]["meas"][k][x] for c in R) for x in ("kept", "n", "right", "rb", "nb", "cabs", "ncab", "false",
                                                           "exact")}
    print(f"| {k} | {100*t['kept']/t['n']:.2f} ({t['kept']} / {t['n']}) | {100*t['right']/t['n']:.1f} | "
          f"{100*t['rb']/t['nb']:.1f} | {t['cabs']} of {t['ncab']} | {t['false']} | {t['exact']} |")
