"""P1.1 (D21): Park and Flynn et al. (2023) joined to the P1.1 builder runner (experiments/node_miqp/diagnostics/
passive_tol.py, beside builder_tol.py). The refusals before any case (seeds above 92; the grid only on the tuning cases;
the Flynn arms outside them only with a committed registered tuning file; EDP layouts not here), the registration check,
the shards, the registered criterion (most MAST meters, then mean line F1, then fewer false lines, then the value nearest
the original), choose's protocol and its beta (logistic IRLS on the libraries' features), the fits (saved, reused only on
the same data, arm and alpha; one per (case-point, arm, alpha) for every eps_r, beta and pair rule), the original rows
equal passive_baselines.run_baseline's, the grid's and apply's rows; and a seed-81 case check: the runner's data are
builder_tol's and main_cases.one's, the 5-day case-point's data are WG's 5 + 0 start data bit for bit, Park's row is
run_baseline's (needs the EDP dev pool; PTID_P0_STRICT=1 fails instead of skipping)."""
import json
import os
import sys
from argparse import Namespace
from pathlib import Path

import numpy as np
import pytest

DIAG = Path(__file__).resolve().parents[2]/"experiments"/"node_miqp"/"diagnostics"
if str(DIAG) not in sys.path:
    sys.path.insert(0, str(DIAG))
import builder_tol as BT                                    # noqa: E402
import passive_tol as PT                                    # noqa: E402
from ptid.runs import flynn                                 # noqa: E402
from ptid.runs import passive_baselines as pb               # noqa: E402
from ptid.tests.test_flynn import linear_feeder             # noqa: E402

STRICT = os.environ.get("PTID_P0_STRICT") == "1"


def missing(why):
    if STRICT:
        pytest.fail(f"{why} (PTID_P0_STRICT=1: no skip)")
    pytest.skip(why)


def args_of(**kw):
    a = dict(seeds=(81,), layouts=PT.L8, pool="dev", per_seed=2, days=(8,), names=None, shard=None, tune_meta=None,
             tune_commit=None, tune_source=None, tune_file=None, methods=PT.METHODS)
    a.update(kw)
    return Namespace(**a)


def chosen_of(lengths=PT.LENGTHS):
    return {a: {str(d): dict(eps_r=.04, beta=[1., 0., 0., 0.], **(dict(alpha=.01) if a == "flynn" else {}))
                for d in lengths} for a in PT.FLYNN}


COMPLETE = dict(kind=PT.KIND, version=PT.VERSION, partial=False, grid_eps=list(PT.GRID_EPS),
                grid_alpha=list(PT.GRID_ALPHA), lengths=list(PT.LENGTHS), pair_rule="global", chosen=chosen_of())
FILE = dict(tune_meta=COMPLETE, tune_commit="abc", tune_source="flynn_tune.json")


def test_a_registration_is_the_protocol():
    assert PT.registered(COMPLETE) == []
    for bad in (dict(COMPLETE, partial=True), dict(COMPLETE, version=0), dict(COMPLETE, grid_eps=[0., .04]),
                dict(COMPLETE, grid_alpha=[.01]), dict(COMPLETE, lengths=[8, 6]), dict(COMPLETE, pair_rule="lambda"),
                dict(COMPLETE, chosen=chosen_of((8, 6))), dict(COMPLETE, kind="builder_tol"), {}, None):
        assert PT.registered(bad)
    assert PT.tune_params(COMPLETE, "flynn", 5) == dict(eps_r=.04, beta=(1., 0., 0., 0.), alpha=.01)
    assert PT.tune_params(COMPLETE, "flynn_v0", 8) == dict(eps_r=.04, beta=(1., 0., 0., 0.))
    with pytest.raises(PT.Refused):
        PT.tune_params(dict(COMPLETE, chosen=chosen_of((8,))), "flynn", 5)


@pytest.mark.parametrize("mode,kw", [
    ("run", dict(seeds=(93,))), ("run", dict(seeds=(81, 94), methods=("park",))), ("grid", dict(seeds=(100,))),
    ("run", dict(seeds=(84,))), ("run", dict(seeds=(84,), methods=("flynn",))),                   # no tuning file
    ("run", dict(seeds=(84,), methods=("flynn_v0",), tune_meta=COMPLETE, tune_source="t.json")),  # not committed
    ("run", dict(seeds=(84,), methods=("flynn",), **dict(FILE, tune_meta=dict(COMPLETE, partial=True)))),
    ("apply", dict(seeds=(85,), methods=PT.FLYNN, **dict(FILE, tune_meta=dict(COMPLETE, grid_eps=[0.])))),
    ("apply", dict(seeds=(85,), methods=PT.FLYNN, days=(5,), **dict(FILE, tune_meta=dict(COMPLETE, chosen=chosen_of(
        (8, 6))), tune_commit=None))),
    ("apply", dict(seeds=(81,), methods=PT.FLYNN)),                                               # apply needs a file
    ("apply", dict(seeds=(81,), methods=PT.FLYNN, days=(5,), tune_meta=dict(COMPLETE, chosen=chosen_of((8,))))),
    ("grid", dict(seeds=(84,), methods=PT.FLYNN)), ("grid", dict(seeds=(81, 85), methods=PT.FLYNN)),
    ("grid", dict(layouts=("A2s",), methods=PT.FLYNN)), ("grid", dict(pool="test", methods=PT.FLYNN)),
    ("grid", dict(methods=PT.FLYNN, tune_file="t.json")),
    ("run", dict(layouts=("F397",), methods=("park",))), ("run", dict(layouts=("X9",), methods=("park",))),
    ("apply", dict(seeds=(93,), methods=PT.FLYNN, **FILE))])
def test_refusals_before_any_case(mode, kw, monkeypatch):
    from ptid.runs import main_cases as mc
    monkeypatch.setattr(mc, "instances", lambda *a, **k: pytest.fail("a case was built"))
    a = args_of(**kw)
    with pytest.raises(PT.Refused):
        PT.case_points(a, any(m in PT.FLYNN for m in a.methods), mode)


@pytest.mark.parametrize("mode,kw", [
    ("run", dict(seeds=(84, 85, 86), methods=("park",), days=(8, 6, 5))),          # Park: no tuning parameter
    ("run", dict(seeds=(81, 82, 83), days=(8, 6, 5))),                              # the tuning cases
    ("grid", dict(seeds=(81, 82, 83), methods=PT.FLYNN, days=(8, 6, 5))),
    ("apply", dict(seeds=(84, 85, 86), methods=PT.FLYNN, days=(8, 6, 5), **FILE)),   # committed and registered
    ("apply", dict(seeds=(81,), methods=PT.FLYNN, tune_meta=dict(COMPLETE, partial=True))),  # a smoke, tuning cases
    ("apply", dict(seeds=(81, 82), layouts=("A2s", "A1b"), methods=PT.FLYNN, **FILE))])
def test_allowed_case_points_are_main_cases_run_cases(mode, kw, monkeypatch):
    """The cases are built as main_cases run builds them (instances' arguments, with_settings at each length)."""
    from ptid.runs import main_cases as mc
    seen = []
    monkeypatch.setattr(mc, "instances", lambda *a, **k: seen.append((a, k)) or iter(()))
    a = args_of(**kw)
    assert PT.case_points(a, any(m in PT.FLYNN for m in a.methods), mode) == []
    assert [x[0] for x in seen] == [(tuple(a.seeds),)]*len(a.days)
    assert all(x[1] == dict(loads="edp", pool=a.pool, layouts=tuple(a.layouts), per_seed=a.per_seed) for x in seen)


class Fake:
    def __init__(self, name, n, hours=192, seed=81):
        self.name, self.n, self.hours, self.seed = name, n, hours, seed


def test_shards_partition_the_case_points():
    pts = [(Fake(f"c{i}", n), d) for i, n in enumerate((52, 52, 55, 55, 68, 68, 74, 74)) for d in (8, 6, 5)]
    parts = [PT.shard_of(pts, f"{i}/5") for i in range(1, 6)]
    flat = [p for part in parts for p in part]
    assert sorted((f.name, d) for f, d in flat) == sorted((f.name, d) for f, d in pts) and len(flat) == len(pts)
    assert max(map(len, parts))-min(map(len, parts)) <= 1
    big = [sum(f.n == 74 for f, _ in part) for part in parts]
    assert max(big)-min(big) <= 1
    assert PT.shard_of(pts, None) == pts
    with pytest.raises(PT.Refused):
        PT.shard_of(pts, "6/5")


# ------------------------------------------------------------------ the criterion and choose
def metric(kept, n=50, f1=(1, 2), false=0, failed=False):
    m = dict(kept=kept, n=n, right=kept, rb=0, nb=0, f1=f1[0]/f1[1], f1_num=f1[0], f1_den=f1[1], false=false, cab=0,
             ncab=1, exact=0)
    return dict(m, failed=True) if failed else m


def grid_row(layout, draw, seed, days=8, score=lambda arm, a, e, rule: metric(10), libs="x.npz", md5="0"):
    g = {}
    for arm in PT.FLYNN:
        g[arm] = {}
        for a in PT.alphas(arm):
            g[arm][PT.akey(a)] = dict(fit=dict(status="ok"))
            for rule in PT.RULES:
                g[arm][PT.akey(a)][rule] = {}
                for e in PT.GRID_EPS:
                    m = score(arm, a, e, rule)
                    g[arm][PT.akey(a)][rule][PT.key(e)] = dict(status="failed" if m.get("failed") else "ok", metrics=m,
                                                               library=dict(size=3, selected=0, selected_kept=m["kept"]))
    n = {"A1": 52, "M1": 52, "N0": 55, "M0": 55, "A2s2": 68, "M2s": 68, "A2p": 74, "M2p": 74}[layout]
    return dict(feeder=f"main_edp_dev_{layout}_{draw}_n{n}_s{seed}", days=days, seed=seed, layout=layout, mode="grid",
                data="passive", grid_eps=list(PT.GRID_EPS), grid_alpha=list(PT.GRID_ALPHA), grid=g,
                libs=dict(file=libs, md5=md5))


def test_the_criterion_most_meters_then_f1_then_false_lines_then_nearest_the_original():
    def rows(score):
        return [grid_row("A1", 0, 81, score=score), grid_row("M1", 1, 82, score=score)]
    best, score = PT.pick(rows(lambda arm, a, e, rule: metric(20 if (e, a) == (.08, .1) else 10)), "flynn")
    assert best == (.08, .1) and score[best]["kept"] == 40
    best, _ = PT.pick(rows(lambda arm, a, e, rule: metric(10, f1=(3, 4) if (e, a) == (.16, .001) else (1, 2))), "flynn")
    assert best == (.16, .001)
    best, _ = PT.pick(rows(lambda arm, a, e, rule: metric(10, false=0 if (e, a) == (.04, .1) else 3)), "flynn")
    assert best == (.04, .1)
    best, _ = PT.pick(rows(lambda arm, a, e, rule: metric(10)), "flynn")     # all tied: the original values
    assert best == (0., .01)
    best, _ = PT.pick(rows(lambda arm, a, e, rule: metric(10 if a != .01 else 5)), "flynn")
    assert best == (0., .001)                    # tied at eps 0 between 0.001 and 0.1: nearer 0.01 is 0.001
    best, _ = PT.pick(rows(lambda arm, a, e, rule: metric(10 if e >= .02 else 5)), "flynn_v0")
    assert best == (.02, None)
    best, _ = PT.pick(rows(lambda arm, a, e, rule: metric(0, failed=True) if e == 0. else metric(1)), "flynn_v0")
    assert best == (.01, None)                   # a failed case-point keeps 0 meters
    best, _ = PT.pick(rows(lambda arm, a, e, rule: metric(30 if (rule, e) == ("lambda", .16) else 10)), "flynn",
                      "lambda")
    assert best == (.16, .01)                    # every alpha ties at eps 0.16: the original alpha


def write_set(tmp_path, lengths=PT.LENGTHS, seeds=PT.TUNING_SEEDS, drop=0, edit=lambda r: r):
    """Grid rows of a full tuning set and their libraries: each library holds three candidates whose second feature
    (F_mea) is lowest exactly at the candidate with the most meters kept."""
    libs = tmp_path/"libs"
    libs.mkdir(exist_ok=True)
    files = []
    for d in lengths:
        rows = []
        for x in PT.L8:
            for i in range(PT.PER_SEED):
                for s in seeds:
                    name = f"{x}_{i}_{s}_{d}"
                    z = {}
                    for arm in PT.FLYNN:
                        for a in PT.alphas(arm):
                            for rule in PT.RULES:
                                for e in PT.GRID_EPS:
                                    k = f"{arm}__a{PT.akey(a)}__e{PT.key(e)}__{rule}"
                                    z[k+"__F"] = np.array([[1., 3., 0., 0.], [2., 1., 0., 0.], [3., 2., 0., 0.]])
                                    z[k+"__kept"] = np.array([10, 30, 20])
                    p = libs/f"{name}.npz"
                    np.savez_compressed(p, **z)
                    rows.append(grid_row(x, i, s, d, libs=p.name, md5=PT.md5_file(p)))
        rows = [edit(r) for r in rows[drop:]]
        f = tmp_path/f"grid_d{d}.jsonl"
        f.write_text("".join(json.dumps(r)+"\n" for r in rows))
        files.append(str(f))
    return files, str(libs)


def run_choose(files, libs, out, partial=False):
    PT.choose(Namespace(rows=files, libs=libs, out=str(out), partial=partial))
    return json.loads(Path(out).read_text())


def test_choose_registers_the_protocol_and_fits_beta(tmp_path):
    files, libs = write_set(tmp_path)
    meta = run_choose(files, libs, tmp_path/"tune.json")
    assert PT.registered(meta) == [] and meta["partial"] is False and meta["lengths"] == [8, 6, 5]
    for arm in PT.FLYNN:
        for d in ("8", "6", "5"):
            c = meta["chosen"][arm][d]
            assert c["eps_r"] == 0. and c.get("alpha", .01) == .01          # all tied: the original values
            assert c["beta_fit"]["libraries"] == 48 and c["beta_fit"]["positives"] == 48
            assert c["in_sample"]["kept_beta"] == 48*30 and c["in_sample"]["kept_f_sen"] == 48*10
            assert flynn.select(np.array([[1., 3., 0., 0.], [2., 1., 0., 0.], [3., 2., 0., 0.]]), c["beta"]) == 1
    assert set(meta["lambda_reading"]["chosen"]) == set(PT.FLYNN) and "never applied" in meta["lambda_reading"]["note"]
    with pytest.raises(PT.Refused, match="exists"):
        run_choose(files, libs, tmp_path/"tune.json")


@pytest.mark.parametrize("why,kw", [
    ("missing", dict(drop=1)), ("lengths", dict(lengths=(8, 6))),
    ("tuning cases", dict(seeds=(81, 82, 84))),
    ("grids", dict(edit=lambda r: dict(r, grid_eps=[0., .04]))),
    ("grid rows only", dict(edit=lambda r: dict(r, mode="apply")))])
def test_choose_refuses_what_is_not_a_registration(tmp_path, why, kw):
    files, libs = write_set(tmp_path, **kw)
    if why in ("missing", "lengths"):
        with pytest.raises(PT.Refused, match="not a registration"):
            run_choose(files, libs, tmp_path/"t.json")
        meta = run_choose(files, libs, tmp_path/"t2.json", partial=True)
        assert meta["partial"] is True and PT.registered(meta)
    else:
        with pytest.raises(PT.Refused):
            run_choose(files, libs, tmp_path/"t.json", partial=True)


def test_choose_refuses_a_library_that_is_not_its_rows(tmp_path):
    files, libs = write_set(tmp_path)
    p = sorted(Path(libs).iterdir())[0]
    np.savez_compressed(p, x=np.zeros(1))                     # replaced after its row was written
    with pytest.raises(PT.Refused, match="md5"):
        run_choose(files, libs, tmp_path/"t.json")


def test_a_case_point_twice_is_refused(tmp_path):
    files, libs = write_set(tmp_path)
    lines = Path(files[0]).read_text().splitlines()
    Path(files[0]).write_text("\n".join(lines+[lines[0]])+"\n")
    with pytest.raises(PT.Refused, match="twice"):
        run_choose(files, libs, tmp_path/"t.json", partial=True)


# ------------------------------------------------------------------ the fits and the rows on synthetic data
class Case(Fake):
    """A synthetic case: the truth's lines; measures stubbed (the case is not a main case)."""
    def __init__(self, n, lines, hours=96, seed=81):
        super().__init__(f"main_edp_dev_A1_0_n{n}_s{seed}", n, hours, seed)
        self.lines = [tuple(C) for C in lines]


def fake_measure(tree, f):
    if tree is None:
        return dict(kept=0, n=f.n, right=0, rb=0, nb=0, f1=0., f1_num=0, f1_den=1, false=0, cab=0, ncab=1, exact=0,
                    failed=True)
    T = {tuple(C) for C in tree}
    hit = len(T & set(f.lines))
    return dict(kept=hit, n=f.n, right=hit, rb=0, nb=0, f1=0., f1_num=2*hit, f1_den=len(T)+len(f.lines),
                false=len(T-set(f.lines)), cab=0, ncab=1, exact=int(T == set(f.lines)))


@pytest.fixture()
def synthetic(monkeypatch):
    """A 7-meter linear feeder (test_flynn's), 96 hours, as a case-point's data; measures stubbed; every Flynn program
    counted."""
    import flynn_check
    d = linear_feeder(20261220, 7, 96, 2e-3)
    data = {k: d[k] for k in ("P", "Q", "Y", "V0sq")}
    f = Case(7, d["lines"])
    monkeypatch.setattr(BT, "data_of", lambda f, probe=None: data)
    monkeypatch.setattr(BT, "measure", fake_measure)
    monkeypatch.setattr(flynn_check, "measure", fake_measure)
    monkeypatch.setattr(PT, "kept_of", lambda tree, f: fake_measure(tree, f)["kept"])
    calls = []
    real = flynn.sensitivity
    monkeypatch.setattr(flynn, "sensitivity", lambda *a, **k: calls.append(a[3]) or real(*a, **k))
    return f, data, calls


def row_args(tmp_path, **kw):
    a = dict(methods=PT.METHODS, fits=(), save_fits=str(tmp_path/"fits"), libs=str(tmp_path/"libs"),
             tune_meta=None, tune_source=None, tune_commit=None, with_original=False)
    a.update(kw)
    return Namespace(**a)


def test_original_rows_are_run_baselines_and_the_lambda_reading_reuses_the_fit(tmp_path, synthetic):
    f, data, calls = synthetic
    row = PT.point(row_args(tmp_path), f, 4, "run")
    assert row["data_md5"] == BT.data_md5(data) and row["mode"] == "run" and len(calls) == 2    # one fit per arm
    for m in PT.METHODS:
        want = pb.run_baseline(m, data["P"], data["Q"], data["Y"], data["V0sq"])
        e = row["methods"][m]
        assert e["status"] == want["status"]
        assert [tuple(C) for C in e["tree"]] == [tuple(C) for C in want["tree"]], m
    for m in PT.FLYNN:
        e = row["methods"][m]
        assert e["params"]["eps_r"] == 0. and e["params"]["beta"] == [1., 0., 0., 0.] and e["rule"] == "global"
        assert e["params"].get("alpha") == (.01 if m == "flynn" else None)
        assert e["lambda_reading"]["rule"] == "lambda" and "never an arm's row" in e["lambda_reading"]["note"]
    assert "original" in row["methods"]["flynn"]["label"] and "never the original" in row["methods"]["flynn_v0"]["label"]
    saved = sorted(p.name for p in (tmp_path/"fits").iterdir())
    assert saved == [PT.fit_name(f, 4, "flynn", .01), PT.fit_name(f, 4, "flynn_v0", None)]
    solved = len(calls)                                     # (run_baseline above solved its own two programs)
    again = PT.point(row_args(tmp_path, save_fits=None, fits=(str(tmp_path/"fits"),)), f, 4, "run")
    assert len(calls) == solved and again["methods"]["flynn"]["tree"] == row["methods"]["flynn"]["tree"]
    assert all(v["reused"] for v in again["fits"].values())


def test_a_fit_is_reused_only_on_its_own_data_arm_and_alpha(tmp_path, synthetic):
    f, data, calls = synthetic
    md5 = BT.data_md5(data)
    fitted, rec = PT.solve_fit(data, f, 4, "flynn_v0", None, md5, str(tmp_path))
    assert rec["status"] == "ok" and rec["saved"] == PT.fit_name(f, 4, "flynn_v0", None)
    got = PT.load_fit([str(tmp_path)], f, 4, "flynn_v0", None, md5)
    assert np.array_equal(got[0]["R"], fitted["R"]) and np.array_equal(got[0]["delta"], fitted["delta"])
    assert got[1]["reused"] and got[1]["program"] == rec["program"]
    assert PT.load_fit([str(tmp_path)], f, 4, "flynn", .01, md5) is None
    with pytest.raises(SystemExit, match="FIT MISMATCH"):
        PT.load_fit([str(tmp_path)], f, 4, "flynn_v0", None, "other")
    with pytest.raises(SystemExit, match="FIT EXISTS"):
        PT.solve_fit(data, f, 4, "flynn_v0", None, md5, str(tmp_path))


def test_a_failed_fit_counts_as_nothing_found(tmp_path, synthetic):
    f, data, calls = synthetic
    bad = dict(data, Q=.25*data["P"])                       # one power factor at every meter: no R_ij fixed (guard)
    fitted, rec = PT.solve_fit(bad, f, 4, "flynn", .01, "x", None)
    assert fitted is None and rec["failure"] == "failed (guard)"
    e = PT.entry(bad, f, "flynn", PT.params_of("flynn"), "global", (fitted, rec))
    assert e["status"] == "failed" and e["metrics"]["kept"] == 0 and e["metrics"]["failed"] and e["tree"] is None


def test_the_grid_fits_once_per_arm_and_alpha_and_keeps_every_library(tmp_path, synthetic):
    f, data, calls = synthetic
    orig = PT.point(row_args(tmp_path, methods=PT.FLYNN), f, 4, "run")
    assert len(calls) == 2
    row = PT.point(row_args(tmp_path, methods=PT.FLYNN), f, 4, "grid")
    assert calls[2:] == [.001, .1]                    # flynn at 0.01 and flynn_v0 reused from the run's fits
    assert row["grid_eps"] == list(PT.GRID_EPS) and row["grid_alpha"] == list(PT.GRID_ALPHA)
    assert set(row["grid"]["flynn"]) == {"0.001", "0.01", "0.1"} and set(row["grid"]["flynn_v0"]) == {"-"}
    for arm, a in (("flynn", "0.01"), ("flynn_v0", "-")):
        cell = row["grid"][arm][a]
        assert cell["fit"]["reused"]
        assert cell["global"]["0"]["tree"] == orig["methods"][arm]["tree"]
        assert cell["lambda"]["0"]["tree"] == orig["methods"][arm]["lambda_reading"]["tree"]
    with np.load(tmp_path/"libs"/row["libs"]["file"]) as z:
        assert row["libs"]["libraries"] == (3+1)*len(PT.GRID_EPS)*2 == len(z.files)//2
        for arm, cells in row["grid"].items():
            for a, cell in cells.items():
                for rule in PT.RULES:
                    for e, x in cell[rule].items():
                        F, kept = z[f"{arm}__a{a}__e{e}__{rule}__F"], z[f"{arm}__a{a}__e{e}__{rule}__kept"]
                        assert F.shape == (x["library"]["size"], 4) and kept[x["library"]["selected"]] == \
                            x["metrics"]["kept"] == x["library"]["selected_kept"]
                        assert x["params"]["eps_r"] == float(e) and x["rule"] == rule
    with pytest.raises(SystemExit, match="LIBS EXIST"):
        PT.point(row_args(tmp_path, methods=PT.FLYNN), f, 4, "grid")


def test_apply_takes_the_tuned_values_and_reuses_the_fits(tmp_path, synthetic):
    f, data, calls = synthetic
    meta = dict(COMPLETE, chosen={"flynn": {"4": dict(eps_r=.08, alpha=.1, beta=[0., 1., 0., 0.])},
                                  "flynn_v0": {"4": dict(eps_r=.02, beta=[1., 1., 0., 0.])}})
    a = row_args(tmp_path, methods=PT.FLYNN, tune_meta=meta, tune_source="t.json (md5 x)", tune_commit="abc",
                 with_original=True)
    row = PT.point(a, f, 4, "apply")
    assert sorted(calls, key=str) == [.01, .1, None]          # flynn at 0.1 and 0.01 (the original), flynn_v0 once
    c = row["calibrated"]
    assert c["flynn"]["params"] == dict(eps_r=.08, alpha=.1, beta=[0., 1., 0., 0.])
    assert c["flynn_v0"]["params"] == dict(eps_r=.02, beta=[1., 1., 0., 0.])
    assert row["label"] == "calibrated, tuning seeds (in-sample)" and row["tune_commit"] == "abc"
    assert "calibrated values" in c["flynn"]["lambda_reading"]["note"]
    assert row["methods"]["flynn"]["params"]["alpha"] == .01 and row["methods"]["flynn_v0"]["tree"] is not None
    want = flynn.library(data["P"], data["Q"], data["Y"], data["V0sq"], False, dict(eps_r=.08, alpha=.1,
                                                                                     beta=(0., 1., 0., 0.)))
    assert [tuple(C) for C in c["flynn"]["tree"]] == list(want["trees"][want["selected"]])
    assert PT.label_of([84, 85], ["A1"]) == "calibrated, held-out dev"
    assert PT.label_of([84], ["A2s"], dict(partial=True)) == \
        "calibrated, held-out layouts (not tuned) (a partial tuning: a smoke)"


def test_calibrated_labels_by_seeds_and_layouts():
    """D21: in-sample only on the tuning cases (81-83 and L8); the regime panel's layouts are held out on any seed
    (review F5); EDP; mixed sets say so."""
    assert PT.cal_label([81, 83], ["A1", "M0"]) == "calibrated, tuning seeds (in-sample)"
    assert PT.cal_label([84, 86], ["A1"]) == "calibrated, held-out dev"
    assert PT.cal_label([81, 84], ["A1"]) == "calibrated, mixed seeds"
    for seeds in ([81], [84], [81, 86]):
        assert PT.cal_label(seeds, ["A2s", "A1b", "A2s3", "A2p2"]) == "calibrated, held-out layouts (not tuned)"
    assert PT.cal_label([81], ["A1", "A2s"]) == "calibrated, mixed layouts (tuned and not tuned)"
    assert PT.cal_label([81], ["F1"]) == "calibrated, EDP"
    assert PT.cal_label([84], ["A1"], probed=True) == "calibrated, held-out dev, probed data"


def test_beta_picks_the_informative_feature():
    rng = np.random.default_rng(3)
    libs = []
    for _ in range(12):
        kept = rng.integers(0, 50, 9)
        F = rng.normal(size=(9, 4))
        F[:, 2] = -kept+.1*rng.normal(size=9)                 # F_pro low exactly where many meters are kept
        libs.append((F, (kept == kept.max()).astype(float), kept))
    b = PT.beta_of(libs)
    assert b["fit"]["libraries"] == 12 and b["beta"][2] > 0
    assert b["in_sample"]["kept_beta"] == b["in_sample"]["best_possible"]
    assert PT.beta_of([])["beta"] == list(PT.ORIGINAL["beta"])


# ------------------------------------------------------------------ seed 81 (needs the EDP dev pool)
def test_seed81_case_point_data_and_park(tmp_path):
    """A1_0 s81 at 5 days: the runner's case-point is main_cases run's and builder_tol's; its data are WG's 5 + 0 start
    data bit for bit (day_replay.start_job: the 6-day case's first 120 hours); Park's row is run_baseline's."""
    from ptid.cases import edp
    if not Path(edp.OUT).exists():
        missing("no EDP dev pool here")
    import day_replay as DR
    from ptid.runs.node_study import Simulator
    name = "main_edp_dev_A1_0_n52_s81"
    a = args_of(seeds=(81,), layouts=("A1",), per_seed=1, days=(5,), names=frozenset({name}), methods=("park",))
    (f, d), = PT.case_points(a, False, "run")
    b = BT.case_points(Namespace(seeds=(81,), layouts=("A1",), pool="dev", per_seed=1, days=(5,),
                                 names=frozenset({name}), grid=None, tols=None, tol_source=None, tol_commit=None,
                                 tol_meta=None))
    assert [(g.name, g.hours, dd) for g, dd, _ in b] == [(f.name, f.hours, d)] == [(name, 120, 5)]
    data = BT.data_of(f)
    f6 = DR.case(dict(feeder=name), 144)
    start = Simulator(f6).hours(0, 120)
    for k in ("P", "Q", "Y", "V0sq"):
        assert np.array_equal(np.asarray(data[k]), np.asarray(start[k])), k
    assert np.array_equal(data["P"], Simulator(f).history()["P"])
    row = PT.point(Namespace(methods=("park",), fits=(), save_fits=None), f, 5, "run")
    want = pb.run_baseline("park", data["P"], data["Q"], data["Y"], data["V0sq"])
    assert row["methods"]["park"]["status"] == want["status"]
    assert row["methods"]["park"]["tree"] == (None if want["tree"] is None else [list(C) for C in want["tree"]])
    assert row["methods"]["park"]["metrics"]["n"] == 52


def write_rows(path, rows):
    path.write_text("".join(json.dumps(r)+"\n" for r in rows))
    return str(path)


def test_samedata_compares_eta_and_md5(tmp_path):
    x0 = [dict(feeder=dict(name=f"c{i}", hours=120), penalty=dict(eta=.01*(i+1)), builder_trees={"rnj": [[0, 1]]},
               arms={}) for i in range(3)]
    st = [dict(feeder=f"c{i}", splits={"1": dict(start=dict(hours=120, penalty=dict(eta=.01*(i+1))))}) for i in range(3)]
    bt = [dict(feeder=f"c{i}", days=5, data_md5=f"m{i}") for i in range(3)]
    w = lambda name, rows: write_rows(tmp_path/name, rows)
    run = lambda a, b, **kw: PT.samedata(Namespace(a=[w("a.jsonl", a)], b=[w("b.jsonl", b)], expect=kw.get("expect", 0),
                                                   subset=kw.get("subset", False), rel=1e-12))
    run(x0, st, expect=3)
    run(bt, bt)
    run(bt[:2], bt, subset=True)
    for a, b, kw in ((x0, st, dict(expect=4)), (bt[:2], bt, {}), (x0, [dict(st[0], splits={"1": dict(start=dict(
            hours=120, penalty=dict(eta=.0100001)))}), *st[1:]], {}), (bt, [dict(bt[0], data_md5="x"), *bt[1:]], {}),
            (x0, bt, {})):
        with pytest.raises(SystemExit):
            run(a, b, **kw)


def test_x0settings_compares_the_recorded_run_settings(tmp_path):
    def row(name, hours=192, limits="mid", arms=("WG",), pf=(.9, .99)):
        return dict(feeder=dict(name=name, hours=hours, v_noise=5e-4, excitation=.32, load_kw=1.5, scale=3., pf=list(pf),
                                single_scale=1., single_flex_kw=0., r_shared=0., pool="dev", seed=81, n=52),
                    limits=limits, load_modelled=False, p_s=dict(setting=2, used=1), penalty=dict(kind="p2",
                    eta_hours=None, eta=.01), arms={a: {} for a in arms})
    w = lambda name, rows: write_rows(tmp_path/name, rows)
    run = lambda a, b, days=8: PT.x0settings(Namespace(a=[w("a.jsonl", a)], b=[w("b.jsonl", b)], days=days))
    run([row("x"), row("y")], [row("z")])
    for a, b, d in (([row("x", limits="short")], [row("z")], 8), ([row("x", arms=("SB",))], [row("z")], 8),
                    ([row("x", pf=(.95, .95))], [row("z")], 8), ([row("x", hours=144)], [row("z", hours=144)], 8),
                    ([row("x"), row("y", limits="short")], [row("z"), row("w", limits="short")], 8)):
        with pytest.raises(SystemExit):
            run(a, b, d)


# ------------------------------------------------------------------ the table (review F3, F6)
def measures(kept, n=52, false=3):
    return dict(kept=kept, n=n, right=30, rb=10, nb=12, f1=.5, f1_num=10, f1_den=20, false=false, cab=0, ncab=1, exact=0)


def bt_row(layout, seed, days=8, kept=40, tol_kept=44):
    name = f"main_edp_dev_{layout}_0_n52_s{seed}"
    return dict(feeder=name, days=days, hours=24*days, n=52, seed=seed, layout=layout, data="passive", data_md5="m",
                metrics={b: {"0": measures(kept), "0.04": measures(tol_kept)} for b in BT.BUILDERS},
                nine_metrics={b: measures(kept) for b in ("rnj", "nj", "rg")})


def fl_row(layout, seed, days=8, status="ok", label="calibrated, held-out dev"):
    e = lambda: dict(status=status, metrics=measures(30), lambda_reading=dict(metrics=measures(31)),
                     program=dict(program=dict(status_name="OPTIMAL" if status == "ok" else "NUMERIC")),
                     grouping=dict(cap_hit=True, wall_hit=False), **({} if status == "ok" else dict(failure="solver")))
    return dict(feeder=f"main_edp_dev_{layout}_0_n52_s{seed}", days=days, hours=24*days, n=52, seed=seed,
                layout=layout, mode="apply", label=label, calibrated={"flynn": e()})


def table_text(tmp_path, capsys, fl, bt, common, tol=True):
    argv = ["table", write_rows(tmp_path/"fl.jsonl", fl), "--bt", write_rows(tmp_path/"bt.jsonl", bt)]
    if tol:
        (tmp_path/"tol.json").write_text(json.dumps(dict(kind="builder_tol", chosen={b: {"8": .04, "6": .04}
                                                                                     for b in BT.BUILDERS})))
        argv += ["--tol-file", str(tmp_path/"tol.json")]
    capsys.readouterr()
    PT.main(argv+(["--common"] if common else []))
    return capsys.readouterr().out


def test_table_common_keeps_the_held_out_case_points_of_mixed_seed_builder_rows(tmp_path, capsys):
    """apply's held-out table: builder_tol rows of seeds 81-86 (one run) beside Flynn rows of 84-86, --common: the
    common case-points are 84-86's, and RNJ-t / RG-t are one method each, labelled held-out on them (labelled per row,
    the in-sample half had been a method of its own and the common set empty: review F3)."""
    bt = [bt_row(x, s) for x in ("A1", "M1") for s in (81, 84)]
    fl = [fl_row(x, 84) for x in ("A1", "M1")]
    out = table_text(tmp_path, capsys, fl, bt, common=True)
    assert "### 8 passive days: 2 case-points (common to every method), seeds [84]" in out
    assert "| RNJ-t (calibrated, held-out dev, tol 0.04) | 2 | 84.6% (88/104) |" in out
    assert "| RG-t (calibrated, held-out dev, tol 0.04) | 2 |" in out
    assert "in-sample" not in out and "mixed" not in out
    assert "| flynn (calibrated, held-out dev) | 2 | 57.7% (60/104) |" in out
    every = table_text(tmp_path, capsys, fl, bt, common=False)
    assert "### 8 passive days: 4 case-points, seeds [81, 84]" in every
    assert "| RNJ-t (calibrated, mixed seeds, tol 0.04) | 4 |" in every and "| rnj | 4 |" in every
    assert "| flynn (calibrated, held-out dev) | 2 |" in every


def test_table_labels_the_regime_panel_held_out_and_the_tuning_cases_in_sample(tmp_path, capsys):
    regime = [bt_row(x, s) for x in ("A2s", "A1b") for s in (81, 84)]
    out = table_text(tmp_path, capsys, [], regime, common=False)
    assert "| RNJ-t (calibrated, held-out layouts (not tuned), tol 0.04) | 4 |" in out
    tuning = [bt_row(x, s) for x in ("A1", "M0") for s in (81, 83)]
    out = table_text(tmp_path, capsys, [fl_row("A1", 81, label="calibrated, tuning seeds (in-sample)")], tuning,
                     common=True)
    assert "### 8 passive days: 1 case-points (common to every method), seeds [81]" in out
    assert "| RNJ-t (calibrated, tuning seeds (in-sample), tol 0.04) | 1 |" in out
    assert "| flynn (calibrated, tuning seeds (in-sample)) | 1 |" in out
    plain = table_text(tmp_path, capsys, [], tuning, common=False, tol=False)
    assert "-t (" not in plain and "| rg | 4 |" in plain


def test_table_flynn_solver_block_counts_statuses_failures_and_limits(tmp_path, capsys):
    fl = [fl_row("A1", 84), fl_row("M1", 84, status="failed")]
    out = table_text(tmp_path, capsys, fl, [bt_row("A1", 84), bt_row("M1", 84)], common=True)
    assert "Flynn programs (solver check)" in out
    assert "| flynn (calibrated, held-out dev) | 2 | 1 | 1 NUMERIC, 1 OPTIMAL | 1 solver | 0 | 2 | 0 |" in out
    assert "MAST accuracy" in out.split("Flynn programs")[0]


def test_x0trees_compares_the_arms_trees(tmp_path):
    row = lambda name, tree, hours=192, arm="SB": dict(feeder=dict(name=name, hours=hours), arms={arm: dict(tree=tree)})
    w = lambda name, rows: write_rows(tmp_path/name, rows)
    run = lambda a, b, expect=0: PT.x0trees(Namespace(a=[w("a.jsonl", a)], b=[w("b.jsonl", b)], expect=expect))
    ref = [row("c1", [[0, 1], [2, 3, 4]]), row("c2", [[1, 2]]), row("c3", [[0, 4]])]
    run([row("c1", [[4, 3, 2], [1, 0]]), row("c2", [[2, 1]])], ref, expect=2)       # canonical lines, A within B
    for a, kw in (([row("c1", [[0, 1]])], {}), ([row("c2", [[1, 2]])], dict(expect=2)),
                  ([row("c2", [[1, 2]], hours=144)], {}), ([row("c2", [[1, 2]], arm="WG")], {})):
        with pytest.raises(SystemExit):
            run(a, ref, **kw)
