"""The cabinet trap, measured (phaseH/search_analysis.md, section 3). On M2p_1 s81 (make_main's case) at 6 and 8 passive
days: the truth's two root cabinet lines A (22 meters) and B (31) and their union C = A u B (the clean compromise).
Relative to the truth without A and B (their sub-lines kept), the H gain (half-BIC units, prices included) of: C alone,
A alone, B alone, A and B (the truth), C with A below it, C with B below it, C with both below it. Also the price per
line, the whitening weight of a line by its size, and the correlation of the two cabinets' offset-free P and Q flows.
Development seed only; changes nothing.
usage: python -B trap_check.py  (PYTHONPATH = topology_study)"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np
from ptid.method.identify import place_load
from ptid.method.sets import canonical, lines_of
from ptid.runs.node_study import Simulator, score
from wrong_cert_check import feeder, model_for
from end_strategies import on_meters

name = "main_edp_dev_M2p_1_n74_s81"
for days in (6, 8):
    f = feeder({"feeder": name}, days)
    n = f.n
    data = Simulator(f).history()
    model = model_for(data, [], n)
    leaves = model.leaves

    def placed(groupings):
        M = canonical(on_meters(groupings, n))
        return lines_of(place_load(model, M)[0] if leaves > n else M, leaves)

    Tm = on_meters(canonical(f.truth()[0]), n)
    tops = [T for T in Tm if not any(set(T) < set(U) for U in Tm)]
    A = next(T for T in tops if len(T) == 22)
    B = next(T for T in tops if len(T) == 31)
    C = tuple(sorted({*A, *B}))
    base = [T for T in Tm if T not in (A, B)]
    h0 = score(model, placed(base))
    gain = lambda extra: h0-score(model, placed([*base, *extra]))
    g = dict(C=gain([C]), A=gain([A]), B=gain([B]), AB=gain([A, B]), CA=gain([C, A]), CB=gain([C, B]),
             CAB=gain([C, A, B]))
    kappa = np.log(model.N)-model.lam
    r = lambda F: np.corrcoef(F[:, list(A)].sum(1), F[:, list(B)].sum(1))[0, 1]
    w = lambda c: c*(1-(2*model.gamma-model.gamma**2)*c/n)
    print("%d days: N %d, price per line %.2f, load leaf %s; top lines %s" % (days, model.N, kappa, leaves > n,
                                                                            sorted(len(T) for T in tops)))
    print("   H gain over the truth without A, B: C (union, %d) %.1f; A (22) %.1f; B (31) %.1f; A+B (truth) %.1f; "
          "C+A %.1f; C+B %.1f; C+A+B %.1f" % (len(C), g["C"], g["A"], g["B"], g["AB"], g["CA"], g["CB"], g["CAB"]))
    print("   pair over C %.1f; best single over C %.1f; pair minus the two singles %.1f" % (
        g["AB"]-g["C"], max(g["A"], g["B"])-g["C"], g["AB"]-g["A"]-g["B"]))
    print("   gamma %.3f; whitening weight of a line by size: 22 -> %.1f, 31 -> %.1f, 53 -> %.1f, 70 -> %.1f" % (
        model.gamma, w(22), w(31), w(53), w(70)))
    print("   flow correlation of A and B: P %.3f, Q %.3f" % (r(model.Pt), r(model.Qt)))
