"""Phase N's repeats (the user, 2026-12-13: "For cases with substantial gains, losses or inconsistent XD repeats,
consider 3-5 additional paired runs"). Picks the cases from the ablation's 8 + 0 rows by the rule fixed in EXPERIMENTS.md
before any row existed, and prints the plan: lines "RUN|label|arms|names|workers" that phaseN.sh runs 3 times each
(main_cases run --names ... --arms ...; an arm and XD on the same worker, one after the other: paired), then the reasons.

The rule. For each of the 48 cases and each arm A of XDG, XD1, XDN, XDW, XDE, XDP, SBD, against XDrep (XD again in the
same batch): kept = meters in the root-preserving MAST with the truth (MAST accuracy x meters), cabs = cabinet lines
found. A differs SUBSTANTIALLY when |kept_A - kept_XDrep| >= 3 or cabs_A != cabs_XDrep. A tree is SEARCH-STOPPED when
a tree or node MIQP of a topology-search step (first tree, generation, re-selection, swaps, root swap) stopped at its
time limit (status 9 in solve_log; the starts' local searches and the bounds' QCQPs are logged but do not count: a
proved tree MIQP after them settles its step whatever they reached; phase M's XD rows have only node_solves, the
certificate's among them, so there any node MIQP with status 9). XD is INCONSISTENT on a case when XDrep's tree
differs from phase M's XD tree (same code, same case: only the time limits differ).
  (a) A differs substantially and either tree is search-stopped: repeat (A, XD). Cabinet differences first, then the
      larger |kept difference|; at most 14.
  (b) XD inconsistent: repeat XD alone. Larger |kept difference| first; at most 4.
  (c) A differs substantially and neither tree is search-stopped (a check that fully proved runs reproduce): at most 2,
      larger |kept difference| first.
At most 20 picks; 3 repeats each, so at most 60 runs at once (an arm's picks share one run per repeat, one worker per
case). Usage, from topology_study: python -B experiments/node_miqp/phaseN/repeat_pick.py N_DIR PHASE_M_XD_ROWS..."""
import sys
from collections import defaultdict
from pathlib import Path

from ptid.method import solvelog
from ptid.method.sets import laminar
from ptid.runs import main_cases as mc
from ptid.runs.node_study import read_rows

ARMS = ("XDG", "XD1", "XDN", "XDW", "XDE", "XDP", "SBD")
SEEDS = (81, 82, 83)
CAP_A, CAP_B, CAP_C = 14, 4, 2
KEPT, LIMIT = 3, 9


def stopped(x):
    if "solve_log" in x:
        return any(e["status"] == LIMIT and e["step"] in solvelog.TOPOLOGY and e["kind"] in ("tree", "node")
                   for e in x["solve_log"])
    return any(s[2] == LIMIT for s in x.get("node_solves", []))


def load(paths, arm):
    """case name -> (feeder record, the arm's record) from rows of seeds 81-83."""
    out = {}
    for p in paths:
        for r in read_rows(p):
            if r["feeder"].get("seed") in SEEDS and arm in r["arms"]:
                out[r["feeder"]["name"]] = (r["feeder"], r["arms"][arm])
    return out


def measures(fd, x):
    f = mc.case_of(fd)
    return dict(kept=f.n-mc.mast_metrics(x["tree"], f)["mast_distance"], cabs=sum(x["found"]),
                tree={tuple(C) for C in x["tree"]}, stopped=stopped(x), ok=laminar(x["tree"]))


def main(n_dir, m_paths):
    n_dir = Path(n_dir)
    rep = load([n_dir/f"abl_XDrep_s81.jsonl", n_dir/f"abl_XDrep_s8283.jsonl"], "XD")
    old = load(m_paths, "XD")
    if len(rep) != 48:
        raise SystemExit(f"XDrep has {len(rep)} of the 48 cases")
    base = {c: measures(*v) for c, v in rep.items()}
    picks_a, picks_c = [], []
    for a in ARMS:
        rows = load([n_dir/f"abl_{a}_s81.jsonl", n_dir/f"abl_{a}_s8283.jsonl"], a)
        for c, v in rows.items():
            x, b = measures(*v), base[c]
            if not (x["ok"] and b["ok"]):
                continue
            dk, dc = x["kept"]-b["kept"], x["cabs"]-b["cabs"]
            if abs(dk) >= KEPT or dc != 0:
                item = (dc != 0, abs(dk), a, c, dk, dc, x["stopped"], b["stopped"])
                (picks_a if x["stopped"] or b["stopped"] else picks_c).append(item)
    picks_b = []
    for c, b in base.items():
        if c in old:
            o = measures(*old[c])
            if o["ok"] and b["ok"] and o["tree"] != b["tree"]:
                picks_b.append((abs(b["kept"]-o["kept"]), c, b["kept"]-o["kept"], b["cabs"]-o["cabs"]))
    picks_a.sort(key=lambda t: (not t[0], -t[1], t[2], t[3]))
    picks_c.sort(key=lambda t: (-t[1], t[2], t[3]))
    picks_b.sort(key=lambda t: (-t[0], t[1]))
    chosen_a, chosen_b, chosen_c = picks_a[:CAP_A], picks_b[:CAP_B], picks_c[:CAP_C]
    by_arm = defaultdict(list)
    for t in [*chosen_a, *chosen_c]:
        by_arm[t[2]].append(t[3])
    for t in chosen_b:
        by_arm["XD"].append(t[1])
    for a in [*ARMS, "XD"]:
        names = sorted(set(by_arm.get(a, [])))
        if names:
            arms = "XD" if a == "XD" else f"{a},XD"
            print(f"RUN|{a}|{arms}|{','.join(names)}|{len(names)}")
    print(f"# candidates: (a) {len(picks_a)}, (b) {len(picks_b)}, (c) {len(picks_c)}; "
          f"picked {len(chosen_a)} + {len(chosen_b)} + {len(chosen_c)}")
    for t in chosen_a:
        print(f"# (a) {t[2]} {t[3]}: kept {t[4]:+d}, cabinet lines {t[5]:+d}, search-stopped arm {t[6]} XDrep {t[7]}")
    for t in chosen_b:
        print(f"# (b) XD {t[1]}: XDrep against phase M kept {t[2]:+d}, cabinet lines {t[3]:+d}")
    for t in chosen_c:
        print(f"# (c) {t[2]} {t[3]}: kept {t[4]:+d}, cabinet lines {t[5]:+d}, no search-stopped tree")
    for t in picks_a[CAP_A:]:
        print(f"# (a) not picked (cap): {t[2]} {t[3]}: kept {t[4]:+d}, cabinet lines {t[5]:+d}")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2:])
