"""The builders' R-hat QP solved again where Gurobi's barrier did not really solve it (written 2026-12-23; in use
since 2026-12-24 where PIPE_REPAIR=1, for the real feeders' groups RFR and EDP3 only; the user: "Repair and repeat").

Found on the real feeders F34 and F95: the barrier either stops with status 12, or reports "optimal" (or "suboptimal") with an R whose
fit to the data is worse than the objective it reports, up to 50 times on F34. `ptid.method.builders.r_hat` accepts the second kind.
It happens where some meters have no load, so that parts of R are free, and another has a load below about 1/1000 of the median, whose
coefficients are lost in rounding. Dual simplex returns a corner solution and is sound in every case tried.

`install()` leaves `r_hat` and its answer alone where the fit of the answer is the objective that the solver reports (to TOL).
Otherwise it solves the same QP with Method 1 (dual simplex) and says so in the log. Only then can a tree change."""

import numpy as np

TOL = 1e-4      # |fit of the returned R - reported objective| / objective: sound cases have at most 3e-6 (dual simplex 3e-5), wrong ones at least 1e-3


def fit(R, Pm, Ym, gamma):
    """||Ym - S Pm R||^2 / ||Ym||^2, S the common-factor projection of r_hat."""
    X = Pm@R
    return float(((Ym-(X-gamma*X.mean(1, keepdims=True)))**2).sum()/max(float((Ym**2).sum()), 1e-300))


def install():
    from ptid.method import builders as B
    if getattr(B, "_repair", None):
        return
    solve, gp = B.r_hat, B.gp
    real = gp.Model

    def once(Pm, Ym, gamma, method):
        """(R or None, what is wrong with it or None) with the solver's own report."""
        seen = {}

        class Model(real):
            def optimize(self, *a):
                if method is not None:
                    self.setParam("Method", method)
                real.optimize(self, *a)
                seen["status"], seen["obj"] = self.Status, 2*self.ObjVal if self.SolCount else None
                if method is None and self.Status == gp.GRB.NUMERIC:      # not r_hat's second try (about an hour on F34, in vain)
                    raise RuntimeError("R-hat QP ended with status 12")
        gp.Model = Model
        try:
            R = solve(Pm, Ym, gamma)
        except RuntimeError as e:
            if "R-hat QP" not in str(e):
                raise
            return None, str(e)
        finally:
            gp.Model = real
        off, obj = fit(R, Pm, Ym, gamma), seen["obj"]
        if seen["status"] != gp.GRB.OPTIMAL or abs(off-obj) > TOL*max(obj, 1e-6):
            return R, f"status {seen['status']}, fit {off:.4f}, reported {obj:.4f}"
        return R, None

    def r_hat(Pm, Ym, gamma):
        R, wrong = once(Pm, Ym, gamma, None)
        if wrong is None:
            return R
        S, still = once(Pm, Ym, gamma, 1)
        if still is not None:
            raise RuntimeError(f"R-hat QP: barrier: {wrong}; dual simplex: {still}")
        print(f"R-HAT REPAIRED: barrier: {wrong}; dual simplex: fit {fit(S, Pm, Ym, gamma):.4f}", flush=True)
        return S
    B.r_hat, B._repair = r_hat, True
