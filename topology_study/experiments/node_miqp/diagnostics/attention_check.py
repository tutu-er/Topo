"""Where does a probing day's attention go, and does each part of the day do what it is meant to do? Run from
topology_study:
    python -B experiments/node_miqp/diagnostics/attention_check.py [LABEL=]ROWS [[LABEL=]ROWS ...]
ROWS: ladder rows or day_replay rows (the 7 + 1 day of split 1). The first file is the proposed day; the others are
read beside it (E4b's one-part-off arms, or the PHI / KAPPA_HALF tests), each pooled over its days.

1. Attention (2026-12-01, the user: do the lateral questions draw too much attention?), per file: the open
   question-hours and the expected evidence of the orders (each hour's "expect", eq. 13) by question kind: cabinet-line
   questions (a meter across a cabinet line, its removal, one child more or less, the node MIQP's other union),
   lateral-line questions (the same edits on a line holding no other line), added laterals ("add"), earlier trees
   ("drop", "led", "T" when another tree leads), new lines, load places, the start's undecided lines ("undecided j":
   ATTACH's T + L, probe_cert.ask; kind added 2026-12-07, when E7's M1_0 s92 first held one). Also the open questions
   left at the end by kind
   (gap below m). Old-day names L<c> count cabinet lines only; simplified-day names L<c> count all lines, mapped through
   the day's start tree (approximate after a rebuild).
2. Each part's aim (2026-12-03, the user: E4b mainly checks whether each part of probing does what it is meant to do,
   not only the accuracy of the tree; EXPERIMENTS.md section 4, "E4b: each part's aim"), one table, the files side by
   side. Per question R of a build (the questions asked from one tree: at hour 0 and at each rebuild):
     added evidence  each hour's expected evidence on R with the order above that with none, both up to R's shortfall
                     delta_R = need_R - gap_R; an hour's cost is shared over its questions by their added evidence;
     decided         R led at some hour of its build, or was no longer open at the build's last hour; in the day's last
                     build: R is the end leader or its end gap is at least m;
     left open       not decided; useless: left open with phi_R - pi_R < 0.1 at its last open hour (only where the log
                     holds phi_R: PHI on, or PHI off with the "phi_off" log of 2026-12-04 on; earlier PHI-off rows
                     hold phi_R = 1, so their useless share is not readable);
     toward          R's tree is closer to the truth (MAST distance) than the tree its build began from: the hour's
                     "toward" log (probe_cert.truth_direction, rows from 2026-12-03 on; earlier rows show "-");
     settled right   toward and led, or away from the truth and decided without leading; settled wrong: the reverse;
     false leader    an hour whose leader is a rival further from the truth than its build's tree (toward < 0); a false
                     added line: an "add" or "new" question away from the truth, answered "no" when decided without
                     leading (E9, 2026-12-04: PS2's aim).
   Calibration (A2-K): for each open question and hour under one leader, the realised gap change to the next hour
   against the hour's predicted evidence (the order's, or the passive one), raw and as the day believed it (times
   kappa_R). Rows from 2026-12-03 on log the answered questions' gaps ("closed"); in earlier rows the hours in which a
   question gets answered drop out, so both ratios read low there: compare files, not the ratio with 1. Brier score of
   pi_R (the chance of being decided at the end with no more orders) in the last build's hours under the end leader,
   against the end gaps.
"""
from collections import Counter, defaultdict
import json
import sys

from ptid.method import mast
from ptid.method.sets import canonical, laminar
from ptid.runs import main_cases as mc
from ptid.runs.node_study import M
from ptid.runs.probe_cert import cabinet_lines

KINDS = ("cabinet line", "lateral line", "added lateral", "new line", "earlier tree", "load place", "undecided line")


def kind_of(name, simplified, lines, cabinets):
    if name.startswith("undecided"):
        return "undecided line"
    if name.startswith("add"):
        return "added lateral"
    if name.startswith(("drop", "led")) or name == "T":
        return "earlier tree"
    if name.startswith("new"):
        return "new line"
    if name.startswith("load"):
        return "load place"
    c = int(name.split()[0][1:])
    if not simplified:
        return "cabinet line"
    return "cabinet line" if c < len(lines) and lines[c] in cabinets else "lateral line"


def read(arg):
    label, _, path = arg.rpartition("=")
    return label or path.replace("\\", "/").split("/")[-1].removesuffix(".jsonl"), [json.loads(x) for x in open(path)]


def day_of(r):
    S = r["splits"]["1"]
    return S, S["days"][-1]


_feeders = {}


def feeder_of(name):
    if name not in _feeders:
        pool, layout, draw, _, seed = name.replace("main_edp_", "").split("_")
        _feeders[name] = mc.make_main(layout, int(seed[1:]), int(draw), pool)
    return _feeders[name]


def on_meters(T, n):
    return canonical(tuple(i for i in C if i < n) for C in T if sum(i < n for i in C) >= 2)


def attention(label, rows):
    hours, evid, left, short, days, order_hours, cost = Counter(), Counter(), Counter(), Counter(), 0, 0, 0.
    for r in rows:
        S, d = day_of(r)
        simplified = "asks" in d["targets"]
        lines = list(canonical(S["start"]["tree"]))
        cabinets = set(cabinet_lines(lines))
        kind = lambda k: kind_of(k, simplified, lines, cabinets)
        days += 1
        cost += d["cost"]
        for e in d["hourly"]:
            for k, g in e["open"].items():
                hours[kind(k)] += 1
                short[kind(k)] += max(e["need"][k]-g, 0.)    # delta_R: its weight in eq. 15
            if e.get("order"):
                order_hours += 1
            for k, x in (e.get("expect") or {}).items():
                evid[kind(k)] += x
        for k, g in d["targets"].get("end", {}).items():
            if g < M:
                left[kind(k)] += 1
    th, te, ts = sum(hours.values()), sum(evid.values()), sum(short.values())
    print(f"\n{label}: {days} days, {order_hours} order hours, {cost/max(days, 1):.0f} CNY a day")
    print("| question kind | open question-hours | shortfall (eq. 15's weight) | orders' expected evidence | "
          "open at the end (per day) |")
    print("| --- | ---: | ---: | ---: | ---: |")
    for k in KINDS:
        if hours[k] or evid[k] or left[k]:
            print(f"| {k} | {100*hours[k]/max(th, 1):.0f}% | {100*short[k]/max(ts, 1e-9):.0f}% | "
                  f"{100*evid[k]/max(te, 1e-9):.0f}% | {left[k]/max(days, 1):.1f} |")


def day_aims(r):
    """The aim measures of one logged day, as sums (pooled over days by `aims`)."""
    S, d = day_of(r)
    f = feeder_of(r["feeder"])
    n, true = f.n, canonical(f.truth()[0])
    tg, hourly = d["targets"], d["hourly"]
    simplified = "asks" in tg
    start = list(canonical(S["start"]["tree"]))
    cabinets = set(cabinet_lines(start))
    kind = lambda k: kind_of(k, simplified, start, cabinets)
    end, end_lead = tg.get("end", {}), tg.get("lead")
    x = Counter(days=1, cny=d["cost"], order_hours=d["hours"], rebuilds=tg.get("asks", 0), n=n)
    # builds: a build starts at hour 0 and at each rebuild ("asked")
    build = []
    for i, e in enumerate(hourly):
        build.append(0 if i == 0 else build[-1]+bool(e.get("asked")))
    last_hour = {b: i for i, b in enumerate(build)}
    final = build[-1] if build else 0
    toward = {b: hourly[i].get("toward") for i, b in enumerate(build) if i == 0 or hourly[i].get("asked")}
    x["logged_toward"] = all(v is not None for v in toward.values()) and bool(toward)
    q = defaultdict(lambda: dict(open=0, added=0., led=False, last=None, gap_phi=None, cny=0.))
    acc = {}                                    # (build, leader, R): [sum r, sum e], as step 3b sums them
    led_before = defaultdict(list)              # build -> the leaders in order (for returns)
    called = set()
    for i, e in enumerate(hourly):
        b, lead = build[i], e["lead"]
        if not led_before[b] or led_before[b][-1] != lead:
            if lead in led_before[b]:
                x["returns"] += 1                # the leader goes back to a tree that led earlier in the build
            if led_before[b]:
                x["leader_changes"] += 1
            led_before[b].append(lead)
        if lead != "T":                          # "T", the tree the build began from, leads by default
            q[b, lead]["led"] = True
            tw = (toward.get(b) or {}).get(lead)
            if tw is not None and tw[0] < 0:     # a false leader (E9)
                x["false_leader_hours"] += 1
                x["cny_false_leader"] += e["cost"]
        expect, passive = e.get("expect"), e.get("passive") or {}
        added = {}
        for k, g in e["open"].items():
            Q = q[b, k]
            Q["open"] += 1
            Q["last"] = i
            Q["kind"] = kind(k)
            if e.get("terms") and k in e["terms"]:
                p, pi, delta, phi = e["terms"][k]
                phi = (e.get("phi_off") or {}).get(k, phi)     # PHI off: the logged phi_R (the day's weight used 1)
                Q["gap_phi"] = phi-pi
            if expect and k in expect and k in passive:
                need = e["need"][k]-g
                added[k] = max(0., min(expect[k], need)-min(passive[k], need))
        total = sum(added.values())
        for k, a in added.items():
            q[b, k]["added"] += a
            share = e["cost"]*a/total if total > 0 else 0.
            s = acc.get((b, lead, k))
            if s and s[1] >= 1. and s[0] < .5*s[1]:
                x["cny_not_arriving"] += share   # orders on R after its realised share fell below half
            x["cny_attributed"] += share
            q[b, k]["cny"] += share
        # calibration: this hour's prediction against the next hour's realised change (same build and leader)
        nxt = hourly[i+1] if i+1 < len(hourly) else None
        if nxt is not None and not nxt.get("asked") and nxt["lead"] == lead:
            for k, g in e["open"].items():
                pred = (expect or {}).get(k, passive.get(k))
                if pred is None:
                    continue
                g1 = nxt["open"].get(k, (nxt.get("closed") or {}).get(k))   # "closed": rows from 2026-12-03 on
                if g1 is not None:
                    r_h = g1-g
                    x["cal_r"] += r_h
                    x["cal_e"] += pred
                    x["cal_ke"] += e["kappa"][k]*pred
                    s = acc.setdefault((b, lead, k), [0., 0.])
                    s[0], s[1] = s[0]+r_h, s[1]+pred
                if k not in nxt["open"] and b == final and lead == end_lead and end.get(k, 2*M) < M:
                    called.add(k)                # answered (left the open set) but below m at the end
        if b == final and lead == end_lead and e.get("terms"):
            for k, (p, pi, delta, phi) in e["terms"].items():
                y = float(k != end_lead and end.get(k, 2*M) >= M)
                x["brier_pi"] += (pi-y)**2
                x["brier_n"] += 1
    x["called_below_m"] = len(called)
    for (b, k), Q in q.items():
        if not Q["open"]:
            continue
        if b == final:
            decided = Q["led"] or k == end_lead or end.get(k, 2*M) >= M
        else:
            decided = Q["led"] or k not in hourly[last_hour[b]]["open"]
        x["questions"] += 1
        x["decided"] += decided
        x["added"] += Q["added"]
        x["added_decided" if decided else "added_open"] += Q["added"]
        x["cny_decided" if decided else "cny_open"] += Q["cny"]
        x["added_kind " + Q["kind"]] += Q["added"]
        if not decided and Q["gap_phi"] is not None and Q["gap_phi"] < .1:
            x["added_useless"] += Q["added"]
            x["useless"] += 1
        if Q["gap_phi"] is not None:
            x["has_phi"] = 1
        tw = (toward.get(b) or {}).get(k)
        if tw is not None:
            x["added_toward" if tw[0] > 0 else "added_away" if tw[0] < 0 else "added_level"] += Q["added"]
            if tw[0] > 0:
                x["toward_q"] += 1
                x["toward_led"] += Q["led"]
            x["settled_right"] += (tw[0] > 0 and Q["led"]) or (tw[0] < 0 and decided and not Q["led"])
            x["settled_wrong"] += (tw[0] > 0 and decided and not Q["led"]) or (tw[0] < 0 and Q["led"])
            if tw[0] < 0 and Q["kind"] in ("added lateral", "new line"):   # a false added line (E9)
                x["false_add"] += 1
                x["false_add_led" if Q["led"] else "false_add_no" if decided else "false_add_open"] += 1
    # new lines (A2-N): true cabinet lines the start tree misses, found by the end of the day
    end_tree = set(on_meters(d["tree"], n))
    true_set, true_cab = set(true), set(cabinet_lines(true))
    missing = true_cab-set(on_meters(start, n))
    x["cab_missing"] = len(missing)
    x["cab_found"] = len(missing & end_tree)
    x["new_led"] = any(e["lead"].startswith("new") for e in hourly)
    if not missing:
        x["added_new_nothing_missing"] = sum(Q["added"] for (b, k), Q in q.items() if k.startswith("new"))
        x["added_nothing_missing"] = sum(Q["added"] for Q in q.values())
    # laterals (A2-A): lines of 2-4 meters in the end tree and not in the start tree
    for C in end_tree-set(on_meters(start, n)):
        if 2 <= len(C) <= 4:
            x["laterals_true" if C in true_set else "laterals_false"] += 1
    # end climb (A2-E)
    climbed = tg.get("climbed")
    if climbed is not None and canonical(climbed) != canonical(tg["lead_tree"]):
        x["climb_acted"] += 1
        dr = mc.right_paths(on_meters(climbed, n), f)[0]-mc.right_paths(on_meters(tg["lead_tree"], n), f)[0]
        x["climb_toward" if dr > 0 else "climb_away" if dr < 0 else "climb_level"] += 1
        x["climb_kept"] += canonical(climbed) == canonical(d["tree"])
    # the accuracy, for context (ladder_accuracy.py has the full table): MAST accuracy first (the user, 2026-12-04)
    x["mast_start"] = n-mast.agreement(on_meters(start, n), true, n)[0]
    x["mast_end"] = n-mast.agreement(on_meters(end_tree, n), true, n)[0]
    x["right_start"] = mc.right_paths(on_meters(start, n), f)[0]
    x["right_end"] = mc.right_paths(list(end_tree), f)[0]
    return x


def pct(a, b, digits=0):
    return "-" if not b else f"{100*a/b:.{digits}f}%"


def ratio(a, b, digits=2):
    return "-" if not b else f"{a/b:.{digits}f}"


ROWS = [  # (part, measure, how to read it from the pooled sums)
    ("orders", "days; CNY a day; order hours a day",
     lambda s: f"{s['days']}; {ratio(s['cny'], s['days'], 0)}; {ratio(s['order_hours'], s['days'], 1)}"),
    ("orders", "questions open at some hour; decided", lambda s: f"{s['questions']}; {pct(s['decided'], s['questions'])}"),
    ("A2-W", "added evidence on questions toward the truth (away, level)",
     lambda s: "-" if not s["toward_known"] else
     f"{pct(s['added_toward'], s['added'])} ({pct(s['added_away'], s['added'])}, {pct(s['added_level'], s['added'])})"),
    ("A2-W", "questions toward the truth: led by the end of their build",
     lambda s: "-" if not s["toward_known"] else f"{s['toward_led']} of {s['toward_q']}"),
    ("A2-W", "settled right; settled wrong",
     lambda s: "-" if not s["toward_known"] else f"{s['settled_right']}; {s['settled_wrong']}"),
    ("A2-W, A2-PHI", "decided questions per 100 CNY", lambda s: ratio(100*s["decided"], s["cny"], 1)),
    ("orders", "CNY on questions left open", lambda s: pct(s["cny_open"], s["cny_attributed"])),
    ("leader", "hours with a false leader; CNY spent under one",
     lambda s: "-" if not s["toward_known"] else f"{s['false_leader_hours']}; {pct(s['cny_false_leader'], s['cny'])}"),
    ("leader", "false added lines (add / new questions): answered no / led / left open",
     lambda s: "-" if not s["toward_known"] else
     f"{s['false_add']}: {s['false_add_no']} / {s['false_add_led']} / {s['false_add_open']}"),
    ("A2-PHI", "added evidence on questions left open", lambda s: pct(s["added_open"], s["added"])),
    ("A2-PHI", "added evidence on useless questions (phi_R - pi_R < 0.1, left open)",
     lambda s: "-" if not s["has_phi"] else f"{pct(s['added_useless'], s['added'])} ({s['useless']} questions)"),
    ("A2-K", "realised / predicted gap change: raw; as believed (kappa_R)",
     lambda s: f"{ratio(s['cal_r'], s['cal_e'])}; {ratio(s['cal_r'], s['cal_ke'])}"),
    ("A2-K", "Brier score of pi_R (last build, end leader)", lambda s: ratio(s["brier_pi"], s["brier_n"], 3)),
    ("A2-K", "CNY on questions whose evidence does not arrive (realised below half)",
     lambda s: pct(s["cny_not_arriving"], s["cny_attributed"])),
    ("A2-K", "questions answered that end below m", lambda s: str(s["called_below_m"])),
    ("A2-N", "missed cabinet lines found by the end; days a new line led",
     lambda s: f"{s['cab_found']} of {s['cab_missing']}; {s['new_led']}"),
    ("A2-N", "added evidence on new lines where no cabinet line is missing",
     lambda s: pct(s["added_new_nothing_missing"], s["added_nothing_missing"])),
    ("A2-A", "laterals added by the end: true; false", lambda s: f"{s['laterals_true']}; {s['laterals_false']}"),
    ("A2-A", "added evidence on added laterals; on cabinet lines",
     lambda s: f"{pct(s['added_kind added lateral'], s['added'])}; {pct(s['added_kind cabinet line'], s['added'])}"),
    ("A2-S", "rebuilds; leader changes; returns to an earlier leader (a day)",
     lambda s: f"{ratio(s['rebuilds'], s['days'], 1)}; {ratio(s['leader_changes'], s['days'], 1)}; "
               f"{ratio(s['returns'], s['days'], 1)}"),
    ("A2-E", "climb acted: toward / away / level; kept after Algorithm 1's rerun",
     lambda s: f"{s['climb_acted']}: {s['climb_toward']} / {s['climb_away']} / {s['climb_level']}; {s['climb_kept']}"),
    ("accuracy", "MAST accuracy: start -> end of the day",
     lambda s: f"{pct(s['mast_start'], s['n'], 1)} -> {pct(s['mast_end'], s['n'], 1)}"),
    ("accuracy", "meters with the right path: start -> end of the day",
     lambda s: f"{pct(s['right_start'], s['n'])} -> {pct(s['right_end'], s['n'])}"),
]


def aims(files):
    sums = []
    for label, rows in files:
        s = Counter()
        known = True
        for r in rows:
            x = day_aims(r)
            known &= bool(x.pop("logged_toward"))
            s.update(x)
        s["toward_known"] = known and bool(rows)
        sums.append(s)
    print("\nEach part's aim (EXPERIMENTS.md section 4, \"E4b: each part's aim\"); the first file is the proposed day")
    print("| part | measure | " + " | ".join(label for label, _ in files) + " |")
    print("| --- | --- |" + " ---: |"*len(files))
    for part, measure, get in ROWS:
        print(f"| {part} | {measure} | " + " | ".join(get(s) for s in sums) + " |")


def crossing(r):
    """The day started from, or ended with, a crossing tree (not laminar: no network). Such a day is abandoned with its
    questions in every file (the user, 2026-12-04), not read; until 79ba0b8 the polish could make one (M2p_0 s81's
    7-day start in stage 0)."""
    S, d = day_of(r)
    return not laminar(S["start"]["tree"]) or not laminar(d["tree"])


if __name__ == "__main__":
    files = [read(a) for a in sys.argv[1:]]
    gone = sorted({r["feeder"] for _, rows in files for r in rows if crossing(r)})
    files = [(label, [r for r in rows if r["feeder"] not in gone]) for label, rows in files]
    print("Abandoned (a crossing start or end tree; the day and its questions left out of every file): "
          + (", ".join(x.replace("main_edp_dev_", "") for x in gone) or "none"))
    for label, rows in files:
        attention(label, rows)
    aims(files)
