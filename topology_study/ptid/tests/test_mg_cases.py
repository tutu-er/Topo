"""The M layouts (microgrid PCC nodes): twins of the A layouts, DERs only at the microgrid nodes."""
import numpy as np

from ptid.runs import main_cases as mc
from ptid.runs.node_probe import participants
from ptid.runs.node_study import BASE_KW


def test_m_twins_and_ders():
    for m, a in (("M1", "A1"), ("M2s", "A2s2"), ("M2p", "A2p"), ("M0", "N0")):
        fm, fa = mc.make_main(m, 81, 0, "dev"), mc.make_main(a, 81, 0, "dev")
        assert (fm.kids, fm.roots, fm.profiles, fm.start, fm.key, fm.topo) == \
               (fa.kids, fa.roots, fa.profiles, fa.start, fa.key, fa.topo)
        assert fm.name != fa.name and fm.der == "mg_balanced" and not fa.der
        (pm, qm, vm), (pa, qa, va) = fm.loads(), fa.loads()
        assert np.array_equal(qm, qa) and np.array_equal(vm, va)        # Q and V0: the twin's
        is_mg = fm.mg()[0]
        assert .4 < is_mg.mean() < .8
        assert np.allclose(pm[:, ~is_mg], pa[:, ~is_mg])                 # plain homes unchanged
        assert (pm[:, is_mg] < pa[:, is_mg]-1e-9).any()                  # PV at the microgrids
        up, down = participants(fm)
        assert np.all((up > 0) == is_mg) and np.allclose(up*BASE_KW, fm.mg()[3]*mc.DERS[fm.der]["room"])
        assert np.allclose(up, down)


def test_mg_battery_limits():
    """The batteries stay within their power and energy: replay the net change of each microgrid node."""
    f = mc.make_main("M1", 81, 1, "dev")
    is_mg, kwp, shift, bat, kwh, tou = f.mg()
    p = np.abs(np.random.default_rng(0).normal(.8, .3, (96*3, f.n)))
    net = f.mg_net(p.copy())
    assert np.all(np.abs(net[:, ~is_mg]-p[:, ~is_mg]) < 1e-12)
    assert np.all(net[:, is_mg] <= np.maximum(p[:, is_mg], mc.FUSE_KW)+1e-9)       # the battery respects the fuse


def test_full_runs_parts_side_by_side(monkeypatch, tmp_path):
    """main_cases.full splits each evaluation into parts (base, passive, split k), runs them side by side and writes
    the base row and the assembled ladder row (probe_cert.assemble, the budget stamped). Threads and a stub part. An
    M case runs two probing days only outside the battery world (D20: menus_world here); in it, more than one split day
    is refused before any part runs (probe_cert.battery_days, the review of 4538c48, F1)."""
    from concurrent.futures import ThreadPoolExecutor
    from types import SimpleNamespace
    import pytest
    from ptid.runs import probe_cert
    ok = dict(found=[True], certified=[True], wrong=0)

    def fake(f, what, budget, switches=(), D_tree=None, limit="mid", arms=("D",), k=None):
        if what == "base":
            return (dict(feeder=dict(name=f.name), roots=[], arms=dict(D=dict(ok, f1=1., tree=[]))),
                    dict(feeder=f.name, rule="cert", proposed=ok, proposed_finished=ok, splits={}, head_seconds=1.))
        if what == "passive":
            return None, dict(ok, seconds=2.)
        return None, dict(start=ok, days=[dict(ok, cost=5.)], seconds=3.*k)

    monkeypatch.setattr(mc, "ProcessPoolExecutor", ThreadPoolExecutor)
    monkeypatch.setattr(mc, "part", fake)
    args = SimpleNamespace(out=str(tmp_path/"base.jsonl"), probe_out=str(tmp_path/"probe.jsonl"), seeds=(81,),
                           widths=None, r_levels=None, loads="synthetic", pool="dev", cabinets=1, layouts=("M1",),
                           kinds=("one", "chain"), per_seed=1, limit=0, budget=(12, 2000, 30000, 20000),
                           probe_switches=(), workers=4, splits=(1, 2), arms=("D",), limits="mid", no_fair=False,
                           days=0, v_noise=0., cable_scale=1.)
    with pytest.raises(NotImplementedError, match="battery world"):
        mc.full(args)                                                   # the battery world: one probing day
    assert not mc.read_rows(args.out) and not mc.read_rows(args.probe_out)
    args.probe_switches = ("menus_world",)
    mc.full(args)
    base, (pr,) = mc.read_rows(args.out), mc.read_rows(args.probe_out)
    assert [r["feeder"]["name"] for r in base] == [pr["feeder"]] and "M1_0" in pr["feeder"]
    assert set(pr["splits"]) == {"1", "2"} and pr["passive"]["seconds"] == 2.
    assert pr["seconds"] == 1.+2.+3.+6. and pr["budget"]["homes"] == 12 and pr["switches"] == ["menus_world"]
    assert probe_cert.assemble(dict(head_seconds=0.), dict(seconds=1.), {})["seconds"] == 1.
    quick = SimpleNamespace(**dict(vars(args), out=str(tmp_path/"b2.jsonl"), probe_out=str(tmp_path/"p2.jsonl"),
                                   no_fair=True, splits=(1,), probe_switches=()))
    mc.full(quick)                                                      # --no-fair: no fair 8 + 0 part
    (pq,) = mc.read_rows(quick.probe_out)
    assert "passive" not in pq and set(pq["splits"]) == {"1"} and pq["seconds"] == 1.+3.
