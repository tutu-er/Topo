"""Phase O (2026-12-14, the user: "investigate whether XD can be simplified further"): XD with end steps or pass swaps
off. The user's R, P, A, B, C are the arms VR, VP, VA, VB, VC; VWR completes the 2 x 2 x 2 of pass swaps x root swap x
prune, VNR is selection and root swap off together. Each V arm removes its end steps where a new tree is finished; VL
also where a probing day's end refines the previous leader. XD and every older
arm are unchanged (the four new settings True), and arms that differ in the end steps alone share one search."""
from dataclasses import asdict, fields, replace

from ptid.method.identify import END_ONLY, Settings
from ptid.runs import main_cases as mc
from ptid.runs import node_probe2


def diff(a, b):
    return {f.name for f in fields(a) if getattr(a, f.name) != getattr(b, f.name)}


ARMS = mc.arm_settings(mc.limits("mid"))
NEW = {"R": {"root_swap"}, "P": {"end_prune"}, "A": {"root_swap", "end_prune"}, "B": {"node_swap", "end_prune"},
       "C": {"node_swap", "root_swap", "end_prune"}, "WR": {"node_swap", "root_swap"}, "NR": {"select", "root_swap"}}
PREV = {"root_swap": "prev_root_swap", "end_prune": "prev_prune"}


def test_each_variant_turns_off_its_steps_alone():
    for v, part in NEW.items():
        prev = {PREV[x] for x in part if x in PREV}
        assert diff(ARMS["XD"], ARMS["V"+v]) == part, v                     # the new tree only
        assert diff(ARMS["XD"], ARMS["V"+v+"L"]) == part | prev, v          # and the previous leader's refinement
        assert all(getattr(ARMS["V"+v+"L"], x) is False for x in part | prev), v


def test_vas_is_va_without_the_leaders_prune():
    """Phase O follow-up (2026-12-15): VAS = VA with the previous leader's prune off; the leader's root swap stays."""
    assert diff(ARMS["VA"], ARMS["VAS"]) == {"prev_prune"}
    assert diff(ARMS["XD"], ARMS["VAS"]) == {"root_swap", "end_prune", "prev_prune"}
    assert ARMS["VAS"].prev_root_swap is True and ARMS["VAS"].prev_prune is False


def test_vas_ablation_turns_off_one_part_each():
    """Phase P (2026-12-15): each ablation arm of VAS is phase N's arm with VAS's end steps; it differs from VAS in its
    one part alone and shares phase N's arm's search. VAS without the polish is XDE at x + 0, without pass swaps VC."""
    vas = ARMS["VAS"]
    end = {"root_swap", "end_prune", "prev_prune"}
    for name, base, part in (("VASG", "XDG", {"wide_node_greedy"}), ("VAS1", "XD1", {"first_votes"}),
                             ("VASN", "XDN", {"select"}), ("VASP", "XDP", {"node_gamma", "prune_gamma", "root_gamma"}),
                             ("VASB", "SBD", diff(ARMS["XD"], ARMS["SBD"]))):
        assert diff(vas, ARMS[name]) == part, name
        assert diff(ARMS[base], ARMS[name]) == end, name
        assert ARMS[name].root_swap is False and ARMS[name].end_prune is False and ARMS[name].prev_prune is False
        assert ARMS[name].prev_root_swap is True and ARMS[name].decided_step is False, name
    assert ARMS["VASB"].wide_node_miqp is False and vas.wide_node_miqp is True
    assert ARMS["VASP"].node_gamma == ARMS["VASP"].root_gamma == 0. and vas.node_gamma == vas.root_gamma == .5
    # VAS less the polish: XDE (end_steps off, so no root swap, polish or prune in either) shares VAS's search
    assert diff(vas, ARMS["XDE"]) - set(END_ONLY) == {"end_steps"} and ARMS["XDE"].end_steps is False
    # VAS less the pass swaps at x + 0 (no previous leader there): VC
    assert diff(vas, ARMS["VC"]) - set(END_ONLY) == {"node_swap"}
    assert all(getattr(ARMS["VC"], x) == getattr(vas, x) for x in ("root_swap", "end_prune"))


def test_xd_and_older_arms_unchanged():
    assert diff(ARMS["X240"], ARMS["XD"]) == {"decided_step"}
    for name, st in ARMS.items():
        if not name.startswith("V") and name not in ("W0", "W1", "W2", "WG", "WS", "WGB", "W0N", "WGT", "W0T", "W0NT", "WGBT"):     # W0-W2 (2026-12-17), WG, WS, WGB, W0N (P0), WGT, W0T, W0NT, WGBT: forms of VLPE
            assert all(getattr(st, x) is True for x in END_ONLY), name
    assert all(getattr(Settings(), x) is True for x in END_ONLY)


def test_arms_share_a_search_only_when_they_differ_in_end_steps():
    key = lambda st: tuple((k, v) for k, v in sorted(asdict(st).items()) if k not in END_ONLY)
    groups = {}
    for name in ("XD", "VR", "VP", "VA", "XDW", "VB", "VC", "VWR", "XDN", "VNR", "XDG",
                 "VRL", "VPL", "VAL", "VBL", "VCL", "VWRL", "VNRL", "VAS", "VAL0",
                 "VASG", "VAS1", "VASN", "VASP", "VASB", "XD1", "XDP", "SBD"):
        groups.setdefault(key(ARMS[name]), set()).add(name)
    assert sorted(map(sorted, groups.values())) == sorted(map(sorted, [
        {"XD", "VR", "VP", "VA", "VRL", "VPL", "VAL", "VAS", "VAL0"}, {"XDW", "VB", "VC", "VWR", "VBL", "VCL", "VWRL"},
        {"XDN", "VNR", "VNRL", "VASN"}, {"XDG", "VASG"}, {"XD1", "VAS1"}, {"XDP", "VASP"}, {"SBD", "VASB"}]))
    assert set(END_ONLY) == {"root_swap", "end_prune", "prev_root_swap", "prev_prune", "prev_margin", "end_polish"}


def test_val0_is_val_with_margin_zero_at_the_day_end():
    """Phase P (2026-12-16, the user: "Use B (margin 0)"): VAL0 = VAL with the day end's margin 0, = VAS without the
    leader's root swap; every other arm keeps the margin m."""
    assert diff(ARMS["VAL"], ARMS["VAL0"]) == {"prev_margin"} and ARMS["VAL0"].prev_margin is False
    assert diff(ARMS["VAS"], ARMS["VAL0"]) == {"prev_root_swap", "prev_margin"}
    assert diff(ARMS["XD"], ARMS["VAL0"]) == {"root_swap", "end_prune", "prev_root_swap", "prev_prune", "prev_margin"}
    assert all(st.prev_margin is True for name, st in ARMS.items() if name not in ("VAL0", "VLP", "VLPE", "W0", "W1", "W2", "WG", "WS", "WGB", "W0N", "WGT", "W0T", "W0NT", "WGBT")) and \
        Settings().prev_margin                  # VLP: phase R's variant of VAL0


def test_the_day_end_margin_decides_the_leader(monkeypatch):
    """refit at a probing day's end: VAL keeps the leader unless the new tree's H is lower by KEEP_MARGIN; VAL0 switches
    at any lower H and keeps the leader on a tie. The leader's polish keeps PREV_POLISH (m) in both."""
    out = {"gate": {"load": False}, "tree": [(0, 2)], "lines": [(0, 2)]}
    monkeypatch.setattr(node_probe2, "identify", lambda *a, **k: out)
    monkeypatch.setattr(node_probe2, "model_of", lambda data, load=False: (type("M", (), {"n": 3, "leaves": 3})(),
                                                                           False))
    polish = []
    monkeypatch.setattr(node_probe2, "finish", lambda model, tree, seconds, margin=1e-3, gamma=None, root_swap=True:
                        polish.append(margin) or (list(tree), []))
    monkeypatch.setattr(node_probe2, "PRUNE_DAYS", True)
    monkeypatch.setattr(node_probe2, "KEEP_BETTER", True)
    monkeypatch.setattr(node_probe2, "DECIDED", False)
    monkeypatch.setattr(node_probe2, "KEEP_MARGIN", 4.6)
    monkeypatch.setattr(node_probe2, "PREV_POLISH", 4.6)
    data = dict(P=None, Q=None, Y=None, V0sq=None, Ppcc=None, Qpcc=None)
    for h_old, h_new, kept in ((100., 99.9, {"VAL": True, "VAL0": False}), (100., 100., {"VAL": True, "VAL0": True}),
                               (100., 95.3, {"VAL": False, "VAL0": False}), (99., 100., {"VAL": True, "VAL0": True})):
        monkeypatch.setattr(node_probe2, "score", lambda model, tree: h_old if list(tree) == [(0, 1)] else h_new)
        for name in ("VAL", "VAL0"):
            polish.clear()
            monkeypatch.setattr(node_probe2, "ST", ARMS[name])
            tree, _, _, was_kept = node_probe2.refit(data, prev=[(0, 1)])
            assert was_kept is kept[name] and tree == ([(0, 1)] if kept[name] else [(0, 2)]), (name, h_old, h_new)
            assert node_probe2.LAST_REFIT["prev"]["margin"] == (4.6 if name == "VAL" else 0.)
            assert polish == [1e-3, 4.6], name


def test_finish_without_root_swap_is_the_polish_alone(monkeypatch):
    calls = []
    monkeypatch.setattr(node_probe2, "node_scan", lambda *a, **k: (_ for _ in ()).throw(AssertionError("scan")))
    monkeypatch.setattr(node_probe2, "polish", lambda model, tree, n, margin=1e-3: calls.append((tree, margin)) or
                        (list(tree), []))
    model = type("M", (), {"n": 4})()
    out, moves = node_probe2.finish(model, [(2, 1), (0, 1, 2)], 10., margin=4.6, root_swap=False)
    assert calls == [(((1, 2), (0, 1, 2)), 4.6)] and out == [(1, 2), (0, 1, 2)] and moves == []
    assert node_probe2.LAST_FINISH == {"skipped": True, "changed": False}


def test_refit_runs_each_place_by_its_own_settings(monkeypatch):
    """refit with a previous leader: the new tree's root swap and prune follow root_swap / end_prune, the leader's
    follow prev_root_swap / prev_prune; a shared search is reused without calling identify."""
    seen = []
    out = {"gate": {"load": False}, "tree": [(0, 1)], "lines": [(0, 1)]}
    monkeypatch.setattr(node_probe2, "identify", lambda *a, **k: seen.append("identify") or out)
    monkeypatch.setattr(node_probe2, "model_of", lambda data, load=False: (type("M", (), {"n": 3, "leaves": 3})(),
                                                                           False))
    monkeypatch.setattr(node_probe2, "finish", lambda model, tree, seconds, margin=1e-3, gamma=None, root_swap=True:
                        seen.append(("finish", margin, root_swap)) or (list(tree), []))
    monkeypatch.setattr(node_probe2, "score", lambda model, tree: 0.)
    from ptid.runs import main_cases
    monkeypatch.setattr(main_cases, "prune", lambda model, tree, gamma=.5: seen.append(("prune", gamma)) or
                        (list(tree), []))
    monkeypatch.setattr(node_probe2, "PRUNE_DAYS", True)
    monkeypatch.setattr(node_probe2, "KEEP_BETTER", True)
    monkeypatch.setattr(node_probe2, "DECIDED", False)
    monkeypatch.setattr(node_probe2, "PREV_POLISH", 4.6)
    data = dict(P=None, Q=None, Y=None, V0sq=None, Ppcc=None, Qpcc=None)
    for name, want in (("XD", [True, True, True, True]), ("VRL", [False, True, False, True]),
                       ("VR", [False, True, True, True]), ("VAL", [False, False, False, False]),
                       ("VA", [False, False, True, True]), ("VPL", [True, False, True, False]),
                       ("VAS", [False, False, True, False])):
        seen.clear()
        monkeypatch.setattr(node_probe2, "ST", ARMS[name])
        node_probe2.refit(data, prev=[(0, 1)])
        fin = [x for x in seen if x[0] == "finish"]
        assert seen[0] == "identify" and [x[2] for x in fin] == [want[0], want[2]], name
        assert [x[1] for x in fin] == [1e-3, 4.6], name                # the leader's polish needs m
        prunes = [i for i, x in enumerate(seen) if x[0] == "prune"]
        fin_i = [i for i, x in enumerate(seen) if x[0] == "finish"]
        assert (any(fin_i[0] < i < fin_i[1] for i in prunes), any(i > fin_i[1] for i in prunes)) == \
            (want[1], want[3]), name
        assert set(node_probe2.LAST_REFIT) == {"new", "prev"} and "kept" in node_probe2.LAST_REFIT["prev"]
    shared = tuple(node_probe2.LAST_SEARCH)
    seen.clear()
    node_probe2.refit(data, search=shared)
    assert "identify" not in seen and node_probe2.LAST_REFIT["new"]["seconds_search"] == round(shared[1], 1)
    assert node_probe2.LAST_REFIT["new"]["seconds_end"] >= 0       # the end steps' own time, not less the search's
    big = (shared[0], 1e6, shared[2])                               # a shared search far longer than this call
    node_probe2.refit(data, search=big)
    assert node_probe2.LAST_REFIT["new"]["seconds_end"] >= 0 and node_probe2.LAST_REFIT["new"]["seconds_search"] == 1e6


def test_the_variants_keep_the_methods_other_parts():
    """Node generation with the wide-node price, re-selection (but VNR), the polish and the certificate stay: XD's
    values in every V arm."""
    for v in NEW:
        for name in ("V"+v, "V"+v+"L"):
            st = ARMS[name]
            assert st.node_gamma == ARMS["XD"].node_gamma > 0 and st.wide_node_miqp and st.end_steps, name
            assert st.select == (v != "NR") and st.decided_step is False and st.prune_gamma == .5, name
            assert replace(st, **{x: True for x in END_ONLY}, node_swap=True, select=True) == ARMS["XD"], name
