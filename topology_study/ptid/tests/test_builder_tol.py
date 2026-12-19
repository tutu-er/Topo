"""P0 track C (D21): RNJ-t and RG-t (builders.rnj / rg with tol) and the runner experiments/node_miqp/diagnostics/
builder_tol.py. tol 0 is the registered builders bit for bit (against builders.py as of c37c1b0, read from git), the
runner's geometry is builder_trees' own, every grid value gives a valid tree, the switch's parse, the refusals (seeds
above 92; no tuning outside seeds 81-83; a committed registered tolerance file elsewhere and on probed data), the
registered criterion, choose's protocol (the registered grid, the three lengths, every tol-0 tree reproduced or
accepted by name), the grid extended to 1.00 (version 3; the 8-value grid's version-2 file no registration), a
case-point's row and its reproduction check, run's resume, and the probed mode (probed_baselines' cases and data, the
tolerance of the rung's days of data)."""
import json
import subprocess
import sys
import types
from argparse import Namespace
from fractions import Fraction
from pathlib import Path

import numpy as np
import pytest

DIAG = Path(__file__).resolve().parents[2]/"experiments"/"node_miqp"/"diagnostics"
if str(DIAG) not in sys.path:
    sys.path.insert(0, str(DIAG))
import builder_tol as BT                                   # noqa: E402
from ptid.method import builders as B                       # noqa: E402
from ptid.method.sets import canonical, laminar, lines_of   # noqa: E402

ORIGINAL = "c37c1b0"           # the code branch before the tolerance (P0, exp/paper_p0_20261218)
STUDY = Path(__file__).resolve().parents[2]


@pytest.fixture(scope="module")
def original():
    """ptid/method/builders.py as of ORIGINAL, as a module of ptid.method (its relative imports resolve there)."""
    try:
        src = subprocess.run(["git", "show", f"{ORIGINAL}:topology_study/ptid/method/builders.py"], cwd=STUDY,
                             capture_output=True, text=True, timeout=60)
    except (OSError, subprocess.SubprocessError):
        pytest.skip("git not available")
    if src.returncode:
        pytest.skip(f"{ORIGINAL} not in this checkout")
    mod = types.ModuleType("ptid.method.builders_original")
    mod.__package__ = "ptid.method"
    exec(compile(src.stdout, "builders_original.py", "exec"), mod.__dict__)
    return mod


def random_geometry(rng, n, noise=0.):
    """(shared, depth) of a random rooted tree over n meters (hidden nodes, edge lengths), with optional noise:
    shared[i, j] the depth of the meters' last common node, capped as builders.geometry caps it."""
    parent, length, leaf_of = {0: None}, {0: 0.}, []
    nodes = [0]
    for _ in range(max(1, n//2)):                          # hidden nodes
        v = len(parent)
        parent[v], length[v] = int(rng.choice(nodes)), float(rng.uniform(.05, 1.))
        nodes.append(v)
    for i in range(n):
        v = len(parent)
        parent[v], length[v] = int(rng.choice(nodes)), float(rng.uniform(.05, 1.))
        leaf_of.append(v)

    def path(v):
        out = []
        while v is not None:
            out.append(v)
            v = parent[v]
        return out
    depth_of = lambda v: sum(length[u] for u in path(v))
    depth = np.array([depth_of(v) for v in leaf_of])
    shared = np.zeros((n, n))
    for i in range(n):
        for j in range(n):
            common = [u for u in path(leaf_of[i]) if u in set(path(leaf_of[j]))][0]
            shared[i, j] = depth_of(common)
    if noise:
        E = noise*rng.standard_normal((n, n))
        shared = np.maximum(0., shared+.5*(E+E.T))
        depth = np.maximum(0., depth+noise*rng.standard_normal(n))
        shared = np.minimum(shared, np.minimum(depth[:, None], depth[None, :]))
        np.fill_diagonal(shared, depth)
    return shared, depth


GEOMETRIES = [(seed, n, noise) for seed in range(12) for n in (4, 9, 17) for noise in (0., 1e-3, .05)]


@pytest.mark.parametrize("seed,n,noise", GEOMETRIES)
def test_tol_zero_is_the_registered_builder_bit_for_bit(original, seed, n, noise):
    shared, depth = random_geometry(np.random.default_rng(seed), n, noise)
    for name in ("rnj", "rg"):
        old = getattr(original, name)(shared, depth)
        assert getattr(B, name)(shared, depth) == old
        assert getattr(B, name)(shared, depth, 0.) == old
        assert getattr(B, name)(shared, depth, tol=0) == old
    assert B.nj(shared, depth) == original.nj(shared, depth)


def synthetic_data(seed=0, n=7, T=160):
    rng = np.random.default_rng(seed)
    P = rng.uniform(.1, 1., (T, n))
    Q = .3*P+.02*rng.standard_normal((T, n))
    shared, _ = random_geometry(rng, n)
    V0sq = 1.+.01*rng.standard_normal(T)
    Y = V0sq[:, None]-2*.01*(P@shared)+1e-4*rng.standard_normal((T, n))
    return P, Q, Y, V0sq


def test_builder_trees_unchanged_and_the_runner_geometry_is_its_own(original):
    """The switch unset: builder_trees (Algorithm 1's candidate lines, main_cases.one's baselines) as before; the
    runner's geometry and nine trees equal builder_trees (one R-hat QP each)."""
    for seed in (0, 1):
        P, Q, Y, V0sq = synthetic_data(seed)
        now = B.builder_trees(P, Q, Y, V0sq)
        assert now == original.builder_trees(P, Q, Y, V0sq)
        g = BT.geometry(P, Q, Y, V0sq)
        assert BT.nine(g) == now
        assert BT.tuned(g, "rnj", 0.) == now[B.NAMES.index("rnj")]
        assert BT.tuned(g, "rg", 0.) == now[B.NAMES.index("rg")]


def test_the_switch_never_reaches_algorithm_1(original, monkeypatch):
    """PTID_BUILDER_TOL is the runner's alone: set or not, builder_trees (Algorithm 1's candidates, main_cases.one's
    baselines) is the original's, and no module of the method reads it."""
    monkeypatch.setenv(BT.ENV, "rnj=0.32,rg=0.32")
    P, Q, Y, V0sq = synthetic_data(2)
    assert B.builder_trees(P, Q, Y, V0sq) == original.builder_trees(P, Q, Y, V0sq)
    readers = [p.name for p in (STUDY/"ptid").rglob("*.py") if BT.ENV in p.read_text(encoding="utf-8", errors="replace")
               and "tests" not in p.parts]
    assert readers == []


@pytest.mark.parametrize("seed,n", [(s, n) for s in range(6) for n in (5, 12, 20)])
def test_every_grid_value_gives_a_tree_and_a_huge_tolerance_the_star(seed, n):
    shared, depth = random_geometry(np.random.default_rng(100+seed), n, 1e-3)
    for name in ("rnj", "rg"):
        fn = getattr(B, name)
        for t in BT.GRID:
            family = fn(shared, depth, t)                   # tree_family raised if a meter were not reached
            lines = lines_of(family, n)
            assert laminar(lines) and all(2 <= len(C) < n for C in lines)
        assert lines_of(fn(shared, depth, 1e6), n) == ()   # every meter on the root: no line


def test_a_tolerance_groups_near_ties():
    """Three meters whose shared paths differ by 1e-6 of the depth: tol 0 nests them, a small tol makes one line."""
    depth = np.ones(3)
    shared = np.array([[1., .5, .5-1e-6], [.5, 1., .5-1e-6], [.5-1e-6, .5-1e-6, 1.]])
    assert set(lines_of(B.rnj(shared, depth), 3)) == {(0, 1)}
    assert lines_of(B.rnj(shared, depth, .01), 3) == ()     # 0, 1, 2 join one hidden node: its line is all meters
    shared4 = np.pad(shared, ((0, 1), (0, 1)))
    shared4[3, 3] = 1.
    depth4 = np.ones(4)
    assert set(lines_of(B.rnj(shared4, depth4), 4)) == {(0, 1), (0, 1, 2)}
    assert set(lines_of(B.rnj(shared4, depth4, .01), 4)) == {(0, 1, 2)}


def test_the_switch_parse(tmp_path, monkeypatch):
    assert BT.parse_tol(None) is None and BT.parse_tol("") is None
    assert BT.parse_tol("rnj=0.04,rg=0.16") == {"rnj": {None: .04}, "rg": {None: .16}}
    tols = BT.parse_tol("rnj@8=0.04,rnj@6=0.08,rg=0.16")
    assert BT.tol_for(tols, "rnj", 8) == .04 and BT.tol_for(tols, "rnj", 6) == .08 and BT.tol_for(tols, "rg", 5) == .16
    with pytest.raises(BT.Refused):
        BT.tol_for(tols, "rnj", 5)
    for bad in ("nj=0.1", "rnj", "rnj=0.1,x=2"):
        with pytest.raises(BT.Refused):
            BT.parse_tol(bad)
    p = tmp_path/"tol.json"
    p.write_text(json.dumps(dict(chosen={"rnj": {"8": .16, "6": .24, "5": .24}, "rg": {"8": .08, "6": .08,
                                                                                     "5": .16}})))
    assert BT.parse_tol(str(p)) == {"rnj": {8: .16, 6: .24, 5: .24}, "rg": {8: .08, 6: .08, 5: .16}}
    assert BT.committed(str(p)) is None                    # not tracked: never a registered tolerance


def args_of(**kw):
    a = dict(seeds=(81,), layouts=BT.L8, pool="dev", per_seed=2, days=(8,), names=None, grid=None, tols=None,
             tol_source=None, tol_commit=None, tol_meta=None)
    a.update(kw)
    return Namespace(**a)


TOLS = {"rnj": {8: .04, 6: .08}, "rg": {8: .16, 6: .16}}
COMPLETE = dict(kind="builder_tol", version=BT.VERSION, partial=False, grid=list(BT.GRID), lengths=list(BT.LENGTHS),
                reproduced=True)                    # a registration, as choose writes it (BT.registered: no reason)
FILE = dict(tols=TOLS, tol_source="t.json", tol_commit="abc")


def test_a_registration_is_the_protocol():
    assert BT.registered(COMPLETE) == []
    for bad in (dict(COMPLETE, partial=True), dict(COMPLETE, version=1), dict(COMPLETE, grid=[0., .04, .16]),
                dict(COMPLETE, lengths=[8]), dict(COMPLETE, lengths=[8, 6]), dict(COMPLETE, reproduced=False),
                {k: v for k, v in COMPLETE.items() if k != "reproduced"}, dict(COMPLETE, kind="other"), {}, None):
        assert BT.registered(bad)


FIRST_GRID = [0., .01, .02, .04, .08, .16, .24, .32]       # the first P1 tune's grid (choose's JSON version 2)


def test_the_extended_grid_and_the_first_tunes_file():
    """EXPERIMENTS.md "Builder tolerance grid extended" (2026-12-19): GRID runs to 1.00 (the first eight values kept,
    six above .32), version 3; the first tune's registration (version 2, the 8-value grid) applies nowhere now, by its
    version and by its grid, each alone; the rows' keys of the new values; the grid survives choose's JSON."""
    assert BT.GRID == (0., .01, .02, .04, .08, .16, .24, .32, .40, .48, .56, .64, .80, 1.00) and BT.VERSION == 3
    assert list(BT.GRID[:8]) == FIRST_GRID and list(BT.GRID) == sorted(set(BT.GRID))
    assert [BT.key(t) for t in BT.GRID[8:]] == ["0.4", "0.48", "0.56", "0.64", "0.8", "1"]
    assert {float(BT.key(t)) for t in BT.GRID} == set(BT.GRID)
    first = dict(COMPLETE, version=2, grid=FIRST_GRID)
    why = BT.registered(first)
    assert len(why) == 2 and why[0].startswith("version 2, the 8-value grid") and "version 3 needed" in why[0]
    assert why[1].startswith(f"grid {FIRST_GRID}")
    assert len(BT.registered(dict(first, version=3))) == 1 and len(BT.registered(dict(COMPLETE, version=2))) == 1
    assert BT.registered(dict(COMPLETE, version=1))[0].startswith("version 1, made before choose checked")
    assert json.loads(json.dumps(dict(COMPLETE)))["grid"] == list(BT.GRID)
    assert BT.registered(json.loads(json.dumps(COMPLETE))) == []


@pytest.mark.parametrize("kw", [
    dict(seeds=(93,)), dict(seeds=(81, 94)), dict(seeds=(100,), grid=BT.GRID),                       # above 92
    dict(seeds=(84,), grid=BT.GRID), dict(seeds=(81, 85), grid=BT.GRID),                             # no tuning there
    dict(seeds=(84,)), dict(seeds=(86,), tols={"rnj": {None: .04}}, tol_source="rnj=0.04"),          # not committed
    dict(seeds=(84,), **FILE, tol_meta=dict(COMPLETE, partial=True)),
    dict(seeds=(84,), **FILE, tol_meta=dict(partial=False)),                                         # not choose's
    dict(seeds=(84,), **FILE, tol_meta=dict(COMPLETE, grid=[0., .04, .16])),                         # a custom grid
    dict(seeds=(84,), **FILE, tol_meta=dict(COMPLETE, lengths=[8, 6])),                              # a length missing
    dict(seeds=(84,), **FILE, tol_meta=dict(COMPLETE, reproduced=False)),                            # not reproduced
    dict(seeds=(84,), **FILE, tol_meta=dict(COMPLETE, version=1)),                                   # before the check
    dict(seeds=(84,), **FILE, tol_meta=COMPLETE, days=(5,)),                                         # no 5-day tol
    dict(seeds=(93,), **FILE, tol_meta=COMPLETE),                                                    # never above 92
    dict(layouts=("F397",), grid=BT.GRID), dict(pool="test", grid=BT.GRID), dict(layouts=("A2s",), grid=BT.GRID)])
def test_refusals_before_any_case(kw, monkeypatch):
    from ptid.runs import main_cases as mc
    monkeypatch.setattr(mc, "instances", lambda *a, **k: pytest.fail("a case was built"))
    with pytest.raises(BT.Refused):
        BT.case_points(args_of(**kw))


def test_a_committed_complete_tuning_applies_on_held_out_seeds(monkeypatch):
    """Seeds 84-86 with a committed, complete tolerance file: the cases are built (the instances' arguments as main_cases
    run's), nothing refused."""
    from ptid.runs import main_cases as mc
    seen = []
    monkeypatch.setattr(mc, "instances", lambda *a, **k: seen.append((a, k)) or iter(()))
    assert BT.case_points(args_of(seeds=(84, 85, 86), **FILE, tol_meta=COMPLETE, days=(8, 6))) == []
    assert [x[0] for x in seen] == [((84, 85, 86),)]*2 and all(x[1]["layouts"] == BT.L8 for x in seen)


def test_grid_and_tolerance_together_refused(monkeypatch):
    monkeypatch.setenv(BT.ENV, "rnj=0.04,rg=0.16")
    with pytest.raises(BT.Refused):
        BT.run(Namespace(grid=BT.GRID, tol_file=None))


def grid_row(layout, draw, seed, kept, f1=None, false=None, days=8, grid=(0., .04, .16), checked=True):
    """A grid row as run writes it (mode grid for the registered GRID, grid-custom otherwise), with its tol-0 check
    (every builder tree equal to the stored row's) unless checked is False. kept: {tol: meters} (missing: 5)."""
    from ptid.method.builders import NAMES
    n = 50
    m = lambda t: dict(kept=kept.get(t, 5), n=n, right=0, rb=0, nb=1, f1=0., f1_num=(f1 or {}).get(t, (1, 2))[0],
                       f1_den=(f1 or {}).get(t, (1, 2))[1], false=(false or {}).get(t, 0), cab=0, ncab=1, exact=0)
    row = dict(feeder=f"main_edp_dev_{layout}_{draw}_n{n}_s{seed}", layout=layout, seed=seed, days=days,
               mode="grid" if tuple(grid) == BT.GRID else "grid-custom", data="passive",
               grid=list(grid), metrics={b: {BT.key(t): m(t) for t in grid} for b in BT.BUILDERS})
    if checked:
        row["check"] = dict(file="ref.jsonl", equal=list(NAMES), differ=[], stored_only={}, here_only={})
    return row


def full_set(**kw):
    return [grid_row(x, i, s, **kw) for x in BT.L8 for i in range(2) for s in BT.TUNING_SEEDS]


def test_the_criterion_most_meters_then_f1_then_false_lines_then_the_smaller_tolerance():
    rows = full_set(kept={0.: 10, .04: 12, .16: 12}, f1={0.: (1, 2), .04: (1, 3), .16: (1, 2)})
    assert BT.pick(rows, "rnj", (0., .04, .16))[0] == .16                     # equal meters: the higher F1
    rows = full_set(kept={0.: 10, .04: 12, .16: 12}, false={0.: 0, .04: 3, .16: 4})
    assert BT.pick(rows, "rnj", (0., .04, .16))[0] == .04                     # equal F1: fewer false lines
    rows = full_set(kept={0.: 12, .04: 12, .16: 12})
    assert BT.pick(rows, "rg", (0., .04, .16))[0] == 0.                       # all equal: the smallest
    rows = full_set(kept={0.: 10, .04: 11, .16: 12}, f1={.16: (0, 2)}, false={.16: 9})
    assert BT.pick(rows, "rg", (0., .04, .16))[0] == .16                      # meters first
    score = BT.pick(rows, "rg", (0., .04, .16))[1]
    assert score[.16]["kept"] == 48*12 and score[.16]["f1"] == 0 and score[0.]["f1"] == Fraction(48, 2)


def test_tuning_set_reads_passive_grid_rows_of_the_tuning_cases_once():
    rows = full_set(kept={0.: 10, .04: 12, .16: 11})
    assert BT.tuning_set(rows) == ((0., .04, .16), 0)
    assert BT.tuning_set(rows[:-1]) == ((0., .04, .16), 1)                    # incomplete: counted, choose decides
    with pytest.raises(BT.Refused):
        BT.tuning_set(rows+rows[:1])                                          # a case-point twice
    with pytest.raises(BT.Refused):
        BT.tuning_set([*rows[:-1], grid_row("A1", 0, 84, kept={0.: 1, .04: 1, .16: 1})])   # a held-out seed
    for bad in ([dict(r, mode="apply") for r in rows], [dict(r, data="probed") for r in rows],
                [*rows[:-1], grid_row("A1", 0, 81, kept={}, grid=(0., .04))]):          # two grids
        with pytest.raises(BT.Refused):
            BT.tuning_set(bad)


def write_sets(tmp_path, lengths=BT.LENGTHS, edit=lambda d, rows: rows, **kw):
    """One rows file per length (the registered GRID by default), each a full tuning set; edit(d, rows) changes one."""
    files = []
    for d in lengths:
        kw2 = dict(dict(kept={0.: 10, .04: 12, .16: 11}, grid=BT.GRID), **kw)
        p = tmp_path/f"bt_d{d}.jsonl"
        p.write_text("".join(json.dumps(r)+"\n" for r in edit(d, full_set(days=d, **kw2))), encoding="utf-8")
        files.append(str(p))
    return files


def choose(files, out, partial=False, accept=""):
    BT.choose(Namespace(rows=files, out=str(out), partial=partial, accept_differ=accept))
    return json.loads(Path(out).read_text(encoding="utf-8"))


def test_choose_registers_the_protocol(tmp_path):
    """The registered grid, the three lengths complete and every row reproduced at tol 0: a registration (partial
    false), which case_points accepts; line F1 recorded as its mean and exact sum."""
    got = choose(write_sets(tmp_path), tmp_path/"tol.json")
    assert got["chosen"] == {b: {"8": .04, "6": .04, "5": .04} for b in BT.BUILDERS}
    assert (got["partial"], got["not_registered"], got["reproduced"], got["accepted_differ"]) == (False, [], True, [])
    assert got["grid"] == list(BT.GRID) and got["lengths"] == [8, 6, 5] and got["version"] == BT.VERSION
    assert BT.registered(got) == [] and BT.parse_tol(str(tmp_path/"tol.json")) == {
        b: {8: .04, 6: .04, 5: .04} for b in BT.BUILDERS}
    cell = got["table"]["rnj"]["8"]["0"]
    assert "f1" not in cell and cell["f1_mean"] == .5 and cell["f1_sum"] == "24" and cell["cases"] == 48
    assert cell["kept"] == 48*10 and list(cell)[0] == "kept"                  # MAST meters first


@pytest.mark.parametrize("why,files_kw,accept", [
    ("grid", dict(grid=(0., .04, .16)), ""),                                  # a custom grid (grid-custom rows)
    ("lengths", dict(lengths=(8,)), ""),                                      # one length (the smoke's)
    ("lengths", dict(lengths=(8, 6)), ""),
    ("missing", dict(edit=lambda d, rows: rows[:-1] if d == 6 else rows), ""),            # incomplete
    ("without the tol-0 check", dict(edit=lambda d, rows: [{k: v for k, v in r.items() if k != "check"}
                                                            for r in rows]), ""),
    ("differ", dict(edit=lambda d, rows: [dict(r, check=dict(r["check"], differ=["rnj"])) if i == 0 and d == 8
                                          else r for i, r in enumerate(rows)]), "")])
def test_choose_refuses_what_is_not_a_registration(tmp_path, why, files_kw, accept):
    files = write_sets(tmp_path, **files_kw)
    with pytest.raises(BT.Refused, match="not a registration"):
        choose(files, tmp_path/"tol.json", accept=accept)
    assert not (tmp_path/"tol.json").exists()
    got = choose(files, tmp_path/"tol.json", partial=True)                   # a smoke: written, marked
    assert got["partial"] is True and any(why in x for x in got["not_registered"]) and BT.registered(got)
    before = (tmp_path/"tol.json").read_bytes()
    with pytest.raises(BT.Refused, match="exists"):                           # never overwritten
        choose(files, tmp_path/"tol.json", partial=True)
    assert (tmp_path/"tol.json").read_bytes() == before


def test_choose_accepts_a_tol0_difference_by_name_only(tmp_path):
    first = "main_edp_dev_A1_0_n50_s81"
    edit = lambda d, rows: [dict(r, check=dict(r["check"], differ=["rnj"])) if r["feeder"] == first and d == 6 else r
                            for r in rows]
    files = write_sets(tmp_path, edit=edit)
    with pytest.raises(BT.Refused, match="differ"):
        choose(files, tmp_path/"tol.json")
    with pytest.raises(BT.Refused, match="do not differ"):
        choose(files, tmp_path/"tol.json", accept=f"{first}@6,{first}@8")    # 8 days reproduced: no acceptance
    got = choose(files, tmp_path/"tol.json", accept=f"{first}@6")
    assert got["partial"] is False and got["reproduced"] is True and BT.registered(got) == []
    assert got["accepted_differ"] == [dict(feeder=first, days=6, differ=["rnj"])]
    with pytest.raises(BT.Refused):
        BT.accepted("A1_0")                                                    # NAME@DAYS


def test_run_marks_a_custom_grid(tmp_path, monkeypatch):
    """--grid without values is the registered grid (mode grid); with values, mode grid-custom, which choose never
    registers."""
    f = types.SimpleNamespace(name="main_edp_dev_A1_0_n52_s81", hours=192)
    monkeypatch.setattr(BT, "case_points", lambda args: [(f, 8, None)])
    monkeypatch.setattr(BT, "point", lambda *a, **k: dict(feeder=f.name, days=8, data="passive", seconds=0.,
                                                          metrics={b: {} for b in BT.BUILDERS}))
    monkeypatch.delenv(BT.ENV, raising=False)
    for grid, mode in ((BT.GRID, "grid"), ((.04, .16), "grid-custom")):
        out = tmp_path/f"{mode}.jsonl"
        BT.run(run_args(out, grid=grid))
        assert json.loads(out.read_text())["mode"] == mode


def run_args(out, **kw):
    return Namespace(**dict(dict(grid=None, tol_file=None, check=(), require_check=False, check_report=False, limit=0,
                                 out=str(out), probed=None), **kw))


def test_run_resumes_and_requires_its_check(tmp_path, monkeypatch):
    fs = [types.SimpleNamespace(name=f"main_edp_dev_A1_{i}_n52_s81", hours=192) for i in range(2)]
    monkeypatch.setattr(BT, "case_points", lambda args: [(f, 8, None) for f in fs])
    seen = []

    def fake_point(f, days, grid, tols, check, report=False, probe=None):
        seen.append((f.name, None if check is None else check[1], report))
        return dict(feeder=f.name, days=days, data="passive", seconds=0., metrics={b: {} for b in BT.BUILDERS})
    monkeypatch.setattr(BT, "point", fake_point)
    monkeypatch.delenv(BT.ENV, raising=False)
    out = tmp_path/"o.jsonl"
    BT.run(run_args(out, limit=1))
    BT.run(run_args(out))                                                       # resumes: the other case only
    BT.run(run_args(out))                                                       # nothing left
    assert seen == [(fs[0].name, None, False), (fs[1].name, None, False)] and len(out.read_text().splitlines()) == 2
    ref = tmp_path/"ref_d8.jsonl"
    ref.write_text(json.dumps(dict(feeder=dict(name=fs[0].name, hours=192), builder_trees={}))+"\n"
                   + json.dumps(dict(feeder=dict(name=fs[1].name, hours=144), builder_trees={}))+"\n"     # 6 days
                   + json.dumps(dict(feeder=dict(name=fs[1].name, hours=192), builder_trees={}, rung=1))+"\n")
    with pytest.raises(BT.Refused, match="--require-check"):                   # fs[1] has no 8-day x + 0 row
        BT.run(run_args(tmp_path/"o2.jsonl", check=[str(ref)], require_check=True))
    assert len(seen) == 2 and not (tmp_path/"o2.jsonl").exists()
    BT.run(run_args(tmp_path/"o3.jsonl", check=[str(ref)], check_report=True))
    assert seen[2:] == [(fs[0].name, "ref_d8.jsonl", True), (fs[1].name, None, True)]


@pytest.fixture(scope="module")
def a1_case():
    """A1_0 s81 at 8 days and its passive data (needs the EDP dev pool)."""
    from ptid.cases import edp
    if not Path(edp.OUT).exists():
        pytest.skip("no EDP dev pool here")
    from ptid.runs import main_cases as mc
    from ptid.runs.node_study import Simulator
    f = mc.with_settings([mc.make_main("A1", 81, 0)], Namespace(days=8, v_noise=0., cable_scale=1.))[0]
    return f, Simulator(f).history()


def test_point_rows_and_the_reproduction_check(a1_case, monkeypatch):
    from ptid.method.builders import NAMES
    f, data = a1_case
    monkeypatch.setattr(BT, "data_of", lambda f, probe=None: data)
    row = BT.point(f, 8, (0., .04), None, None)
    assert (row["data"], row["tol_days"], row["days"], row["hours"]) == ("passive", 8, 8, 192)
    assert all(canon_md5(row["nine"][b]) == A1_0_STORED[b] for b in BT.BUILDERS)
    assert set(row["metrics"]["rnj"]) == {"0", "0.04"} and list(row["metrics"]["rnj"]["0"])[0] == "kept"
    assert all(row["metrics"][b]["0"] == row["nine_metrics"][b] for b in BT.BUILDERS)
    assert row["data_md5"] == BT.data_md5(data) and "check" not in row and "tol" not in row
    stored = dict(builder_trees=row["nine"])
    again = BT.point(f, 8, None, {"rnj": {8: .04}, "rg": {8: .16}}, (stored, "ref.jsonl"))
    assert again["check"] == dict(file="ref.jsonl", equal=list(NAMES), differ=[], stored_only={}, here_only={})
    assert again["tol"] == {"rnj": .04, "rg": .16} and set(again["metrics"]["rg"]) == {"0", "0.16"}
    assert again["metrics"]["rnj"]["0.04"] == row["metrics"]["rnj"]["0.04"]
    cut = dict(builder_trees=dict(row["nine"], rnj=row["nine"]["rnj"][1:]))    # a stored RNJ tree one line short
    with pytest.raises(SystemExit, match="REPRODUCTION FAILED"):
        BT.point(f, 8, None, None, (cut, "ref.jsonl"))
    rep = BT.point(f, 8, None, None, (cut, "ref.jsonl"), report=True)
    assert rep["check"]["differ"] == ["rnj"] and rep["check"]["stored_only"] == {"rnj": []}
    assert rep["check"]["here_only"] == {"rnj": [tuple(row["nine"]["rnj"][0])]}


# ------------------------------------------------------------------ probed data (--probed)
def probe_row(name, hours=144, pf=(.9, .99), kind="battery"):
    """A probing row (day_replay's x5) whose rung 1 is one logged day without orders (a NOORD-like day)."""
    hourly = [dict(hour=h, order={}) for h in range(24)]
    S = dict(start={}, days=[dict(hourly=hourly)], switches=dict(world=dict(kind=kind)), pf=list(pf))
    if hours:
        S["hours"] = hours
    return dict(feeder=name, refit_arm="VAL0", start_arm="WG", splits={"1": S})


def probed_args(tmp_path, rows, **kw):
    p = tmp_path/"x5.jsonl"
    p.write_text("".join(json.dumps(r)+"\n" for r in rows), encoding="utf-8")
    return args_of(**dict(dict(probed=[str(p)], split=1, days=None), **kw))


A81 = "main_edp_dev_A1_0_n52_s81"


@pytest.mark.parametrize("rows,kw,why", [
    ([probe_row(A81)], dict(grid=BT.GRID), "never enter the tuning"),
    ([probe_row("main_edp_dev_A1_0_n52_s93")], {}, "above"),
    ([probe_row(A81)], dict(tols=TOLS, tol_source="rnj=0.04,rg=0.16"), "fixed tolerances only"),
    ([probe_row(A81)], dict(**FILE, tol_meta=dict(COMPLETE, partial=True)), "not a registered tuning"),
    ([probe_row(A81)], dict(FILE, tol_meta=COMPLETE, tols={"rnj": {8: .04, 5: .04}, "rg": {8: .16, 5: .16}}),
     "no tolerance for rnj at 6 days"),                                      # 5 + 1 takes the 6-day value
    ([probe_row("main_edp_feeder_F83_0_n51_s81")], {}, "committed tolerance file"),          # EDP: the file always
    ([probe_row("main_edp_dev_A1_0_n52_s84")], {}, "committed tolerance file"),              # held-out seeds
    ([probe_row(A81, hours=None)], {}, "no hours"),
    ([probe_row(A81), probe_row(A81)], {}, "twice")])
def test_probed_refusals_before_any_case(tmp_path, monkeypatch, rows, kw, why):
    import probed_baselines as pb
    from ptid.runs import main_cases as mc
    monkeypatch.setattr(pb, "case", lambda *a, **k: pytest.fail("a case was built"))
    monkeypatch.setattr(mc, "instances", lambda *a, **k: pytest.fail("a case was built"))
    with pytest.raises(BT.Refused, match=why):
        BT.case_points(probed_args(tmp_path, rows, **kw))


def test_probed_case_points_are_probed_baselines_cases(tmp_path, monkeypatch):
    """Each rung's case is probed_baselines.case(name, the rung's days of data, its pf); its length (and tolerance's)
    is X + K; rungs without probing days are skipped; --names applies."""
    import probed_baselines as pb
    made = []
    monkeypatch.setattr(pb, "case", lambda name, days, pf: made.append((name, days, pf)) or
                        types.SimpleNamespace(name=name, hours=24*days))
    other = "main_edp_dev_M1_1_n40_s82"
    skipped = dict(probe_row(other), splits={"1": dict(probe_row(other)["splits"]["1"], days=[])})
    pts = BT.case_points(probed_args(tmp_path, [probe_row(A81), probe_row(other, hours=120), skipped]))
    assert made == [(A81, 6, (.9, .99)), (other, 5, (.9, .99))]
    assert [(f.name, d, p["k"], p["file"]) for f, d, p in pts] == [(A81, 6, 1, "x5.jsonl"), (other, 5, 1, "x5.jsonl")]
    made.clear()
    BT.case_points(probed_args(tmp_path, [probe_row(A81), probe_row(other)], names=frozenset({other})))
    assert made == [(other, 6, (.9, .99))]


def test_probed_point_is_probed_baselines_data_at_the_rungs_length(a1_case, tmp_path):
    """A1_0 s81, a 5 + 1 rung without orders in the battery world: the data are probed_baselines.probed_data's, the
    nine builders are builder_trees on them (as probed_baselines' rows hold them), and RNJ-t / RG-t take the 6-day
    tolerances (the rung's days of data), not the 5-day ones."""
    import probed_baselines as pb
    from ptid.method import builders as B
    from ptid.runs import main_cases as mc
    f, d, probe =BT.case_points(probed_args(tmp_path, [probe_row(A81)]))[0]
    assert (d, f.hours, f.pf) == (6, 144, (.9, .99)) and f == pb.case(A81, 6, mc.pf_of(probe["split"]))
    tols = {"rnj": {5: .32, 6: .04, 8: .32}, "rg": {5: .32, 6: .16, 8: .32}}
    row = BT.point(f, d, None, tols, None, probe=probe)
    data = pb.probed_data(f, probe["split"])
    assert row["data"] == "probed" and row["tol"] == {"rnj": .04, "rg": .16} and row["tol_days"] == 6
    assert row["probed"] == dict(file="x5.jsonl", k=1, x=5, world="battery", probe_hours=24)
    assert row["data_md5"] == BT.data_md5(data)
    want = B.builder_trees(data["P"], data["Q"], data["Y"], data["V0sq"], None)
    assert [canonical([tuple(C) for C in row["nine"][b]]) for b in B.NAMES] == [canonical(t) for t in want]
    assert set(row["metrics"]["rnj"]) == {"0", "0.04"} and set(row["metrics"]["rg"]) == {"0", "0.16"}


# the stored seed-81 row (phaseW/d8_WG_s81.jsonl, made on the server at ea6c5b7): A1_0's RNJ and RG at 8 days (md5 of
# the lines sorted by size, then members, compact JSON), which this PC reproduced (2026-12-18); a case of another machine
# can differ where a builder sits on a near-tie (RNJ's exact-zero tests, RG's 1e-9 contraction): 5 of 288 trees did
A1_0_STORED = {"rnj": (50, "c1719daae473eecd6dc699e28e8a0a0f"), "rg": (34, "6712be60c7279245add0e72ddf3477b5")}


def canon_md5(tree):
    import hashlib
    t = sorted((sorted(int(i) for i in C) for C in tree), key=lambda C: (len(C), C))
    return len(t), hashlib.md5(json.dumps(t, separators=(",", ":")).encode()).hexdigest()


def test_a_stored_seed81_row_at_tol_zero():
    """A1_0 s81, 8 days: the runner's RNJ and RG at tol 0 are the stored row's (needs the EDP dev pool)."""
    from ptid.cases import edp
    if not Path(edp.OUT).exists():
        pytest.skip("no EDP dev pool here")
    from ptid.runs import main_cases as mc
    from ptid.runs.node_study import Simulator
    f = mc.with_settings([mc.make_main("A1", 81, 0)], Namespace(days=8, v_noise=0., cable_scale=1.))[0]
    data = Simulator(f).history()
    g = BT.geometry(data["P"], data["Q"], data["Y"], data["V0sq"])
    for b in BT.BUILDERS:
        assert canon_md5(BT.tuned(g, b, 0.)) == A1_0_STORED[b]
