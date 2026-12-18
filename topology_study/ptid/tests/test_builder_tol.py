"""P0 track C (D21): RNJ-t and RG-t (builders.rnj / rg with tol) and the runner experiments/node_miqp/diagnostics/
builder_tol.py. tol 0 is the registered builders bit for bit (against builders.py as of c37c1b0, read from git), the
runner's geometry is builder_trees' own, every grid value gives a valid tree, the switch's parse, the refusals (seeds
above 92; no tuning outside seeds 81-83; a committed tolerance file elsewhere) and the registered criterion."""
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
COMPLETE = dict(kind="builder_tol", partial=False)


@pytest.mark.parametrize("kw", [
    dict(seeds=(93,)), dict(seeds=(81, 94)), dict(seeds=(100,), grid=BT.GRID),                       # above 92
    dict(seeds=(84,), grid=BT.GRID), dict(seeds=(81, 85), grid=BT.GRID),                             # no tuning there
    dict(seeds=(84,)), dict(seeds=(86,), tols={"rnj": {None: .04}}, tol_source="rnj=0.04"),          # not committed
    dict(seeds=(84,), tols=TOLS, tol_source="t.json", tol_commit="abc", tol_meta=dict(COMPLETE, partial=True)),
    dict(seeds=(84,), tols=TOLS, tol_source="t.json", tol_commit="abc", tol_meta=dict(partial=False)),  # not choose's
    dict(seeds=(84,), tols=TOLS, tol_source="t.json", tol_commit="abc", tol_meta=COMPLETE, days=(5,)),  # no 5-day tol
    dict(seeds=(93,), tols=TOLS, tol_source="t.json", tol_commit="abc", tol_meta=COMPLETE),          # never above 92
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
    assert BT.case_points(args_of(seeds=(84, 85, 86), tols=TOLS, tol_source="t.json", tol_commit="abc",
                                  tol_meta=COMPLETE, days=(8, 6))) == []
    assert [x[0] for x in seen] == [((84, 85, 86),)]*2 and all(x[1]["layouts"] == BT.L8 for x in seen)


def test_grid_and_tolerance_together_refused(monkeypatch):
    monkeypatch.setenv(BT.ENV, "rnj=0.04,rg=0.16")
    with pytest.raises(BT.Refused):
        BT.run(Namespace(grid=BT.GRID, tol_file=None))


def grid_row(layout, draw, seed, kept, f1=None, false=None, days=8, grid=(0., .04, .16)):
    n = 50
    m = lambda t: dict(kept=kept[t], n=n, right=0, rb=0, nb=1, f1=0., f1_num=(f1 or {}).get(t, (1, 2))[0],
                       f1_den=(f1 or {}).get(t, (1, 2))[1], false=(false or {}).get(t, 0), cab=0, ncab=1, exact=0)
    return dict(feeder=f"main_edp_dev_{layout}_{draw}_n{n}_s{seed}", layout=layout, seed=seed, days=days, mode="grid",
                grid=list(grid), metrics={b: {BT.key(t): m(t) for t in grid} for b in BT.BUILDERS})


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


def test_choose_reads_complete_tuning_sets_only(tmp_path):
    rows = full_set(kept={0.: 10, .04: 12, .16: 11})
    assert BT.tuning_set(rows) == (0., .04, .16)
    with pytest.raises(BT.Refused):
        BT.tuning_set(rows[:-1])                                              # incomplete
    assert BT.tuning_set(rows[:-1], partial=True)
    with pytest.raises(BT.Refused):
        BT.tuning_set(rows+rows[:1])                                          # a case-point twice
    with pytest.raises(BT.Refused):
        BT.tuning_set([*rows[:-1], grid_row("A1", 0, 84, kept={0.: 1, .04: 1, .16: 1})])   # a held-out seed
    with pytest.raises(BT.Refused):
        BT.tuning_set([dict(r, mode="apply") for r in rows])
    files = []
    for d in (8, 6):
        p = tmp_path/f"bt_d{d}.jsonl"
        p.write_text("".join(json.dumps(dict(r, days=d))+"\n" for r in full_set(kept={0.: 10, .04: 12, .16: 11})))
        files.append(str(p))
    out = tmp_path/"tol.json"
    BT.choose(Namespace(rows=files, out=str(out), partial=False))
    got = json.loads(out.read_text())
    assert got["chosen"] == {"rnj": {"8": .04, "6": .04}, "rg": {"8": .04, "6": .04}} and not got["partial"]
    assert BT.parse_tol(str(out)) == {"rnj": {8: .04, 6: .04}, "rg": {8: .04, 6: .04}}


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
