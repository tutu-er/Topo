"""The whole 7 + 1 procedure checked against its own rules (2026-12-04, the user: "set 7 + 1, PHI on + KAPPA_HALF as
default; check all the procedure"). Either the study's own rung is run here, as main_cases runs it (probe_settings
with the budget 12 homes, 2000 CNY an hour, 30000 a day; Algorithm 1 = X240): Algorithm 1 on the passive days, one
probing day, Algorithm 1 at its end; on the 12-meter check feeder of standalone/alg2_smoke.py (2 passive days), or on a
main case of seed 81. Or logged rows are read (ladder rows or day_replay rows, split 1). Every rule is checked on the
logs:
  switches    the rung records the default day (PHI, KAPPA_HALF, accuracy weights, pi "decided", kappa "usefulness",
              a_R one, steady, new lines, end climb, stakes) and, when run here, Algorithm 1 inside is X240
  trees       the start tree, the day's leader, the climbed leader and the end tree are laminar (no crossing lines)
  orders      each hour: at most HOMES homes, CNY within the hour's cap and the day's, each home within its room, the
              hour's total within the power cap, and the cost is the order's CNY at the offer prices
  questions   every open question: gap below its need, need >= m, delta_R > 0, kappa_R in [KAPPA_MIN, 1]
  weights     w_R = 2 p_R max(0, phi_R - pi_R) / n * m / max(delta_R, 0.1) from the logged terms (within the range their
              rounding allows); 0 <= pi_R, phi_R <= 1;
              phi_R < pi_R is counted, not a failure: the weight is 0 then, as max(0, phi_R - pi_R) gives (above m more
              evidence also spreads the end gap; below m the two rates are found at different hours: probe_cert.PHI)
A row whose start tree crosses (made before 79ba0b8) is abandoned and listed. A day_replay row made before 2026-12-04
holds the start's switches, not the replay's: its switches are not checked.
  feedback    kappa_of is direction-free at p0 = 1/2 (the default), and a gap that does not move lowers kappa
Prints one line per rule (ok / FAIL with the first cases); exit code 1 on any failure. Run from topology_study:
    python -B experiments/node_miqp/diagnostics/procedure_check.py                 # the check feeder (about 3 min)
    python -B experiments/node_miqp/diagnostics/procedure_check.py M1 0            # a main case, seed 81 (an hour)
    python -B experiments/node_miqp/diagnostics/procedure_check.py --rows ROWS [--days D]   # logged rows (no run)
--days: the days of the rows' cases, x + 1 (8 by default; 6 for 5 + 1, 4 for 3 + 1). The rows do not hold them, and
the hour's power cap is made from the case's days (probe_cert.order_cap: A from the x passive days, M from the mean
demand over the x + 1 days), so a 5 + 1 row checked at 8 days meets a different cap (2026-12-05: 9 false "power cap"
failures on E4's 5 + 1 rows before this flag).
Runs at commit 71769df or earlier: it reads the hourly "terms" and the first freeze's weight switches, removed from
the probing day at OF (2026-12-19).
"""
import json
import sys
from dataclasses import replace

from ptid.method import mast
from ptid.method.sets import canonical, laminar
from ptid.runs import main_cases as mc, node_probe, node_probe2, probe_cert as P, probe_order_exact
from ptid.runs.node_study import BASE_KW, M, Feeder, Simulator, truth

DEFAULT = dict(phi=True, kappa_half=True, weights="accuracy", pi="decided", kappa="usefulness", a_r="one", steady=True,
               new_lines=True, end_climb=True, stakes=True, lead_margin=M)    # lead_margin: since 2026-12-04
fails = {}
below = [0, 0]                  # question-hours with phi_R < pi_R (weight 0): gap below m, gap at least m


def check(rule, ok, what):
    fails.setdefault(rule, [])
    if not ok:
        fails[rule].append(what)


def check_rung(f, rung, label, replay_old=False):
    day = rung["days"][-1]
    log = day["hourly"]
    sw = rung.get("switches") or day.get("switches") or {}
    if replay_old:                              # a day_replay row before 2026-12-04: the start's switches
        print(f"  {label}: replayed before 2026-12-04, switches not logged")
    for k, v in ({} if replay_old else DEFAULT).items():
        check("switches", sw.get(k) == v, f"{label}: {k}={sw.get(k)}")
    for name, T in (("start", rung["start"]["tree"]), ("end", day["tree"]), ("leader", day["targets"]["lead_tree"]),
                    ("climbed", day["targets"].get("climbed") or [])):
        check("trees", laminar(T), f"{label} {name}")
    up, down = node_probe.participants(f)
    cap_hour, cap_day = node_probe2.CAPS[node_probe2.ARM]
    cap = P.order_cap(Simulator(f).hours(0, f.hours-24), f)
    ps, spent, n = node_probe.PS, 0., f.n
    for e in log:
        h, u = e["hour"], {int(i): a/BASE_KW for i, a in (e["order"] or {}).items()}       # the rows hold kW
        spent += e["cost"]
        cny = sum((ps.price_up if a > 0 else ps.price_down)*abs(a) for a in u.values())*BASE_KW
        check("orders", len(u) <= probe_order_exact.HOMES, f"{label} hour {h}: {len(u)} homes")
        check("orders", e["cost"] <= cap_hour+0.5, f"{label} hour {h}: {e['cost']} CNY")
        check("orders", all(-down[i]-1e-4 <= a <= up[i]+1e-4 for i, a in u.items()), f"{label} hour {h}: room")
        check("orders", sum(abs(a) for a in u.values()) <= cap+5e-4, f"{label} hour {h}: power cap")
        check("orders", abs(cny-e["cost"]) <= 0.1+2e-3*cny, f"{label} hour {h}: cost {e['cost']} against {cny:.2f}")
        for k, g in e["open"].items():
            need, kap = e["need"][k], e["kappa"][k]
            check("questions", g < need+0.006 and need >= M-0.006, f"{label} hour {h} {k}: gap {g} need {need}")
            check("questions", P.KAPPA_MIN-0.006 <= kap <= 1.0, f"{label} hour {h} {k}: kappa {kap}")
        for k, (p, pi, delta, phi) in (e.get("terms") or {}).items():
            # the row rounds p, pi, phi to 3 decimals, delta to 2 and the weight to 4: the logged weight must lie in the
            # range the rounded terms allow (until 2026-12-04 a 3% tolerance, which a delta just above its 0.1 floor
            # and a small phi - pi exceed once z is dropped)
            w, lw = 2*p*max(0., phi-pi)/n*M/max(delta, .1), e["weight"][k]
            lo = 2*max(0., p-5e-4)*max(0., phi-pi-1e-3)/n*M/max(delta+.005, .1)
            hi = 2*(p+5e-4)*max(0., phi-pi+1e-3)/n*M/max(delta-.005, .1)
            check("weights", lo-5e-5-1e-9 <= lw <= hi+5e-5+1e-9,
                  f"{label} hour {h} {k}: logged {lw}, terms give {w:.4f} (range {lo:.4f}-{hi:.4f}; p {p}, pi {pi}, "
                  f"delta {delta}, phi {phi})")
            g = e["open"][k]
            check("weights", -1e-9 <= pi <= 1+1e-9 and -1e-9 <= phi <= 1+1e-9, f"{label} hour {h} {k}: pi {pi} phi {phi}")
            if phi < pi-0.002:
                below[g >= M-0.006] += 1
            check("questions", delta >= 0, f"{label} hour {h} {k}: delta {delta}")     # logged to 0.01
    check("orders", spent <= cap_day+1, f"{label}: {spent:.0f} CNY in the day")
    T = canonical(truth(f)[0])
    acc = {}
    for name, X in (("start", rung["start"]["tree"]), ("end", day["tree"])):
        on = canonical(tuple(i for i in C if i < n) for C in X if sum(i < n for i in C) >= 2)
        acc[name] = 100*(n-mast.agreement(on, T, n)[0])/n if laminar(on) else float("nan")
    kap = [x for e in log for x in e["kappa"].values()]
    print(f"{label}: MAST accuracy {acc['start']:.1f}% -> {acc['end']:.1f}%, kept {day['kept']}, {day['hours']} order "
          f"hours, {day['cost']:.0f} CNY, rebuilds {day['targets']['asks']}, {len(kap)} question-hours "
          f"(kappa below 1 in {sum(x < .995 for x in kap)}, min {min(kap, default=1.):.2f})")


def main():
    mc.probe_settings((12, 2000, 30000, 20000), (), "X240")
    check("feedback", P.kappa_of(1., 2., .5) == P.kappa_of(-1., 2., .5), "kappa_of not direction-free at p0 = 1/2")
    check("feedback", P.kappa_of(0., 6., .5) < .7, "a gap that does not move keeps kappa")
    days = None
    if "--days" in sys.argv:                    # the rows' case days (see the docstring)
        i = sys.argv.index("--days")
        days = int(sys.argv[i+1])
        del sys.argv[i:i+2]
    if sys.argv[1:2] == ["--rows"]:
        for fn in sys.argv[2:]:
            for line in open(fn):
                r = json.loads(line)
                pool, layout, draw, _, seed = r["feeder"].replace("main_edp_", "").split("_")
                f = mc.make_main(layout, int(seed[1:]), int(draw), pool)
                if days and 24*days != f.hours:
                    f = replace(f, hours=24*days)
                S, label = r["splits"].get("1"), f.label.replace("edp_dev_", "")+f"_s{f.seed}"
                if not S or not S["days"]:
                    continue
                if not laminar(S["start"]["tree"]):
                    print(f"  {label}: abandoned (a crossing start tree, made before 79ba0b8)")
                    continue
                check_rung(f, S, label, replay_old="replay" in r and "start_switches" not in S)
    else:
        sys.path.insert(0, "standalone")
        import alg2_smoke
        f = mc.make_main(sys.argv[1], 81, int(sys.argv[2]), "dev") if len(sys.argv) > 2 else Feeder(**alg2_smoke.FEEDER)
        rung = P.split_rung(f, 1)
        check("switches", node_probe2.ST == mc.arm_settings(mc.limits(mc.PROBE_LIMITS))["X240"], "Algorithm 1 not X240")
        check_rung(f, rung, getattr(f, "label", "check feeder"))
    for rule in ("switches", "trees", "orders", "questions", "weights", "feedback"):
        bad = fails.get(rule, [])
        print(f"{rule:10s} {'ok' if not bad else 'FAIL'}" + ("" if not bad else f" ({len(bad)}): " + "; ".join(bad[:4])))
    print(f"question-hours with phi_R below pi_R (weight 0 by the clamp): {below[1]} with the gap at least m, "
          f"{below[0]} below m")
    sys.exit(1 if any(fails.values()) else 0)


if __name__ == "__main__":
    main()
