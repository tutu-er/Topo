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
        assert fm.name != fa.name and fm.der == "mg_today" and not fa.der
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
