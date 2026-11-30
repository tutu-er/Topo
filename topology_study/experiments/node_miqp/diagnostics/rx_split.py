"""Is the fitted r / x split of the cabinet lines arbitrary (Q = P tan(phi) for every home)? The true tree's fit on
8 passive days: r and x of each cabinet line (ohm) against the truth (r = 2.5 mOhm, x = 0.4 r)."""
import dataclasses
import sys

import numpy as np

from ptid.method.model import Fitter
from ptid.method.sets import basis, canonical
from ptid.runs import main_cases as mc
from ptid.runs.node_study import BASE_KV, BASE_MVA, Simulator, model_of

ZB = BASE_KV**2/BASE_MVA
for layout, draw in [x.split(":") for x in sys.argv[1].split(",")]:
    f = mc.make_main(layout, 81, int(draw), "dev")
    data = Simulator(f).history()
    model, _ = model_of(data)
    fam = canonical([*basis(model.leaves), *canonical(f.truth()[0])])
    theta = Fitter(model, fam).rss(fam)[1]
    k = len(fam)
    corr = np.corrcoef(data["P"].sum(1), data["Q"].sum(1))[0, 1]
    print(f"{layout}_{draw}: corr(sum P, sum Q) {corr:.5f}")
    for L in f.root_lines():
        j = fam.index(tuple(L))
        print(f"   cabinet {len(L)}: r {theta[j]*ZB*1e3:.2f} mOhm, x {theta[k+j]*ZB*1e3:.2f} mOhm "
              f"(r + x tan = {(theta[j]+theta[k+j]*mc.TAN_PF)*ZB*1e3:.2f}; truth 2.50, 1.00, {2.5+1.0*mc.TAN_PF:.2f})")
    lat = [C for C in fam if 3 <= len(C) <= 5][:3]
    for C in lat:
        j = fam.index(C)
        print(f"   lateral {len(C)}: r {theta[j]*ZB*1e3:.1f} mOhm, x {theta[k+j]*ZB*1e3:.1f} mOhm")
