"""A diagnostics script with the screened feeders' cases and a chain of probing days (PLAN_LONG.md), for remaining/jobs.py (PIPE_WRAPPER): python long_tool.py SCRIPT ARGS

sf_tool.py, and for the second and later probing days of a case with microgrids:
  LONG_PASSIVE   the ordinary days before the chain (5 without it)
  PIPE_PAST      DAY1.jsonl:DAY2.jsonl..., the chain's days so far. The hours before the day are then the ordinary days and these days as they ran (past), and every battery starts the day
                 with the charge that they left (carry)
  PIPE_LEAD_END  1: the day's own closing search is left out (multi_day.lead_end); PROP's day end is leader_fixed.py --dual

households.Microgrids starts a day from the charge of the ordinary days, so a second probing day in a row would lose the first day's charge (probe_cert.battery_days refuses it for that reason).
carry gives it the charge of one world that runs through all the days so far. The method (questions, orders, searches) is not touched."""

import os


def one_day(r):
    """The 24 hours of a stored probing day."""
    D = r["splits"]["1"]["days"]
    assert len(D) == 1 and [h["hour"] for h in D[0]["hourly"]] == list(range(24)), "not one whole day"
    return D[0]["hourly"]


def accepted(e, n):
    """The hour's accepted orders as delivered (pu for each customer; probe_cert.rebuild_day)."""
    import numpy as np
    from ptid.runs.node_study import BASE_KW
    if not e.get("order"):
        return None
    u = np.zeros(n)
    for i, a in e["delivery"]["accepted"].items():
        u[int(i)] = a/BASE_KW
    return u


def carry(R, X):
    """households.Microgrids for the days after R (the chain's stored days, after X ordinary days): the charge at the day's start is what those days left."""
    from ptid.runs import households as hh
    plain = hh.Microgrids.__init__

    def init(self, f, sim, first_hour):
        plain(self, f, sim, first_hour)
        k = first_hour//24-X
        if k <= 0:
            return
        assert first_hour % 24 == 0 and k <= len(R), f"hour {first_hour}: the chain has {len(R)} days after {X}"
        w = object.__new__(hh.Microgrids)
        plain(w, f, sim, 24*X)
        for j, e in enumerate(h for r in R[:k] for h in one_day(r)):
            w.deliver(j, accepted(e, f.n))
        self.soc = w.soc
    hh.Microgrids.__init__ = init
    return plain


def past(R, X):
    """Simulator.hours from hour 0 over more than the ordinary days: these, then the chain's stored days."""
    from ptid.runs import households as hh, node_study as ns, probe_cert as P
    plain, end = ns.Simulator.hours, 24*(X+len(R))
    quiet = not any(e.get("order") for r in R for e in one_day(r))          # then the hours after the chain are ordinary ones (noord_check.py asks for them)

    def hours(self, first, count, order=None, order_q=None):
        if first or count <= 24*X:
            return plain(self, first, count, order, order_q)
        assert order is None and order_q is None and (count == end or count > end and quiet), f"{count} hours asked of a chain with {end}"
        data = plain(self, 0, 24*X)
        for d, r in enumerate(R):
            S = r["splits"]["1"]
            assert r["feeder"] == self.f.name and S["hours"] == 24*(X+d+1), f"{r['feeder']}: not day {d+1} of {self.f.name}"
            data = P.rebuild_day(self.f, self, data, 24*(X+d), one_day(r), hh.kind_of(S["switches"]))
        return data if count == end else ns.join(data, plain(self, end, count-end))
    ns.Simulator.hours = hours
    return plain


def main():
    import sf_tool
    sf_tool.install()
    if os.environ.get("PIPE_PAST"):
        import jobs
        R, X = [jobs.rows(p)[0] for p in os.environ["PIPE_PAST"].split(os.pathsep)], int(os.environ.get("LONG_PASSIVE", "5"))
        carry(R, X)
        past(R, X)
    if os.environ.get("PIPE_LEAD_END") == "1":
        import multi_day
        multi_day.lead_end()
    sf_tool.main()


if __name__ == "__main__":
    main()
