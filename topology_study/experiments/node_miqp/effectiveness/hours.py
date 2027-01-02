"""Every hour of the stored probing days, as numbers: questions, orders, offers, evidence expected and seen, solver. No search.

    python -B hours.py RUNS OUT.json      NOORD (P1_closedR), PROP at a quarter, one and four times psi (PSN, CLN), RAND-H and EXC (BMK): 96 cases

One record a day: case, method, rep, value (V = m psi, CNY) and hours, a list of 24 with
  open        questions open when the hour begins               unsure    the sum of their weights 2 / (1 + e^(gap/2)), twice the expected number of wrong ones
  kw, up, down, users, cost                                      of the order that was accepted
  paid, kwh                                                      settled, delivered
  can         kW that the microgrids offer in all, each in its larger direction (not logged for homes)
  plan        evidence (H) that the order was expected to add over no order, summed over the open questions, each counted up to what it still needs, with kappa: the objective's own E_R(u) - E_R(0)
  worth       the same weighted by w_R: the objective is V / m times this, less the cost
  raw, seen   the gap change expected with the order (q/2, without kappa), and the one that came, over the questions open in this and the next hour under one leader
  new         the leader is new in this hour: its questions were built again
  sum, got    as plan, without taking off E_R(0), and what came of it: the gap change, counted up to what the question still needed (both over the questions of raw and seen)
  status, gap the order MIQP's end and (bound - J) / bound. Without a finite bound (nobound) the gap is not known: None; files made before 2027-01-02 hold 1 there, so read it with `gap(h)` only.
              A known gap of 1 is another thing: the best order found gains no more than it costs, while the bound still allows a gain
"""
import json
import math
import sys
from pathlib import Path

M, CAP = 4.6, lambda n: float(max(1, round(.2*n)))
LAYOUTS = ("A1", "A2p", "A2s2", "N0", "M0", "M1", "M2p", "M2s")


def expected(delta, q):
    """E[min(delta, e)], e ~ N(q / 2, q): prediction.expected_evidence."""
    if q <= 0:
        return min(delta, 0.)
    s = math.sqrt(q)
    a = (q/2-delta)/s
    return q/2-(q/2-delta)*.5*(1+math.erf(a/math.sqrt(2)))-s*math.exp(-a*a/2)/math.sqrt(2*math.pi)


def weight(gap):
    return 2/(1+math.exp(min(50., gap/2)))


def gap(h):
    """The known gap of an hour's order problem, or None."""
    return None if h.get("nobound") else h["gap"]


def solver(hours):
    """How the order problems of these hours ended: dict(problems, proved, known=[gaps of those stopped with a bound], unknown=stopped without one, other=ended in another way than by proof or by time; they too are in known or unknown)."""
    S = [h for h in hours if "status" in h]
    stop = [h for h in S if h["status"] != "optimal"]
    known = [gap(h) for h in stop if gap(h) is not None]
    return dict(problems=len(S), proved=len(S)-len(stop), known=sorted(known), unknown=len(stop)-len(known), other=sum(h["status"] != "time limit" for h in stop))


def hour(h, after):
    u, d, s = h["order"] or {}, h.get("delivery") or {}, h.get("solver") or {}
    x = dict(open=len(h["open"]), unsure=round(sum(weight(g) for g in h["open"].values()), 4), new=bool(h["asked"]),
             kw=round(sum(map(abs, u.values())), 4), up=round(sum(v for v in u.values() if v > 0), 4), down=round(-sum(v for v in u.values() if v < 0), 4),
             users=len(u), cost=h["cost"] or 0., paid=d.get("settled", 0.) or 0., kwh=d.get("kwh_delivered", 0.) or 0.)
    if "offered_up" in d:
        x["can"] = round(sum(max(v, d["offered_down"].get(k, 0.)) for k, v in d["offered_up"].items())+sum(v for k, v in d["offered_down"].items() if k not in d["offered_up"]), 2)
    e, p = h.get("expect"), h.get("passive")
    if e and p:
        gain = {k: expected(h["need"][k]-h["open"][k], 2*h["kappa"][k]*e[k])-expected(h["need"][k]-h["open"][k], 2*h["kappa"][k]*p[k]) for k in e}
        x["plan"], x["worth"] = round(sum(gain.values()), 5), round(sum(weight(h["open"][k])*g for k, g in gain.items()), 5)
    if e and after is not None and not after["asked"] and after["lead"] == h["lead"]:
        both = {**after["open"], **after.get("closed", {})}
        on = [k for k in e if k in both]
        x["raw"], x["seen"] = round(sum(e[k] for k in on), 4), round(sum(both[k]-h["open"][k] for k in on), 4)
        x["sum"] = round(sum(expected(h["need"][k]-h["open"][k], 2*h["kappa"][k]*e[k]) for k in on), 4)
        x["got"] = round(sum(min(h["need"][k]-h["open"][k], both[k]-h["open"][k]) for k in on), 4)
    if s.get("status"):
        b, j = s.get("bound"), max(s["J"], 0.)
        x["nobound"] = b is None or not math.isfinite(b)
        x["status"], x["gap"] = s["status"], None if x["nobound"] else 0. if b <= 0 else round(max(0., b-j)/b, 4)
    return x


def day(r, method, rep, value):
    H = r["splits"]["1"]["days"][0]["hourly"]
    assert len(H) == 24 and [h["hour"] for h in H] == list(range(24))
    f = r["feeder"] if isinstance(r["feeder"], str) else r["feeder"]["name"]
    _, _, _, x, k, n, s = f.split("_")
    first = H[0]
    return dict(case=f, start=sorted(sorted(C) for C in r["splits"]["1"]["start"]["tree"]), layout=x, set="M" if x[0] == "M" else "A", draw=int(k), n=int(n[1:]), seed=int(s[1:]), method=method, rep=rep, value=value, cap=CAP(int(n[1:])),
                first=dict(gaps=first["open"], passive=first.get("passive"), expect=first.get("expect")), hours=[hour(h, H[i+1] if i < 23 else None) for i, h in enumerate(H)])


def main(runs, out):
    R, P = Path(runs), Path(runs)/"PIPE"
    Z = [day(json.loads(x), "NOORD", 1, 0.) for x in open(R/"P1_closedR/x5_WGTnoord_s8186.jsonl", encoding="utf-8")]
    for kind, method, reps, value in (("CLN new", "PROP", 1, 20000.), ("PSN psi5000", "PROP", 1, 5000.), ("PSN psi80000", "PROP", 1, 80000.), ("BMK RAND-H", "RAND-H", 5, 20000.), ("BMK EXC", "EXC", 1, 20000.)):
        g, tag = kind.split()
        for part, seeds in (("81", [81]), ("8286", range(82, 87))):
            assert (P/(g+part)/"PASSED").exists()
            for x in LAYOUTS:
                for s in seeds:
                    for k in (0, 1):
                        for i in range(1, reps+1):
                            j = f"{tag}{i if method != 'PROP' else ''}_{x}_{k}_s{s}"
                            r = json.loads(open(P/(g+part)/"jobs"/j/"day.jsonl", encoding="utf-8").readline())
                            assert r["budget"]["value"] == value and r["budget"]["homes"] is None, j
                            Z.append(day(r, method, i, value))
    n = {}
    for z in Z:
        n[z["method"], z["value"]] = n.get((z["method"], z["value"]), 0)+1
    begin, other = {}, {}
    for z in Z:                                                                   # every arm of a case begins with the same tree and readings; its questions are the same unless a node MIQP stopped at its 60 s
        t = begin.setdefault(z["case"], (z["start"], z["first"]["gaps"]))
        assert t[0] == z.pop("start"), z["case"]
        if t[1] != z["first"]["gaps"]:
            other.setdefault(z["case"], []).append([z["method"], z["value"], z["rep"]])
    print("cases whose questions at hour 0 are not the same in every arm:", len(other), {c[13:]: len(v) for c, v in other.items()})
    Path(out).write_text(json.dumps(Z), encoding="utf-8", newline="\n")
    print(len(Z), "days", n)


if __name__ == "__main__":
    main(*sys.argv[1:3])
