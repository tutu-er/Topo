"""Which part of w_R makes the difference (2026-12-06, the user: "identify why A2-W is worse, which part of w_R made
the difference"). E4b's A2-W (equal weights, STAKES=0) ended two A days below 8 + 0 (A2s2_1_s81 68 -> 60 and N0_1_s81
55 -> 47 meters kept), the default day none. This replays a day of ROWS (day_replay.job: the row's own start tree,
the same data, only the day differs) with eq. 15's weight
    w_R = 2 p_R * max(0, phi_R - pi_R) * (1 / n) * (m / delta_R)        (probe_cert.question_weights, a_R = 1)
built from the parts named in KEEP only (each part left out counts 1): KEEP=all is the default day, KEEP=none every
question weighs 1 (A2-W's day, without its STAKES=0 skip of the order rate, which the orders never read). Leaving out
1/n alone only scales every weight by n, so it tests the level of spending; the other three change which questions
the orders serve. probe_cert is not edited: question_weights is replaced in each worker for its replay.
The line price is the frozen p_s = 2 on every feeder (model.P_S, checked in every job; the user, 2026-12-06: "set ps=2
for all cases, under this circumstance to test A2W"). E4b ran before the freeze with the measured rule, p_s = 1 on the
A feeders and M2s_0 (a line costing about 2.7 < m in H), and with the hourly leader the best-scored tree (before D9).
Run from topology_study:
    python -B experiments/node_miqp/diagnostics/weight_parts.py ROWS OUT WORKERS FEEDERS KEEP[;KEEP ...] [FIRST]
        [--days D]
(--days: the case's days when the rows do not keep them, as day_replay.py; rows since 2026-12-06 keep them)
FEEDERS: all, or names such as A2s2_1,N0_1. KEEP: all, none, or parts joined by "+" from p, phipi, n, mdelta (e.g.
"phipi+n+mdelta" leaves out 2 p_R), optionally ":FEEDER,..." to run it on those feeders only. Each KEEP writes OUT with
its name inserted before ".jsonl" (OUT_all.jsonl, OUT_phipi+n+mdelta.jsonl, ...). The days of the FIRST feeders start
first, then KEEPs in the order given, longest first. KEEP=n: every question weighs 1/n (equal weights at the default
scale; the user, 2026-12-06: "we may should use 1/n in A2-W"). Part phalf: 2 p_R with p_R = 1/(1 + e^(g_R / 2)),
g_R = H_R - H_lead, in place of 1/(1 + e^g_R) (2026-12-06, the user: "the strategy of p_R ... is right, but
1/(1 + exp g_R) is too huge for questions nearly dropped; can we fix it?"; p_r_calibration.py on phase B's 96 days:
the chance R is closer to the truth falls as 1/(1 + e^(0.07 + 0.54 g)), 95% interval of the slope 0.40-0.74).
Runs at commit 71769df or earlier: it reads probe_cert.odds, probing_settles, HALF_GAP and the order rates, removed
from the probing day at OF (2026-12-19).
"""
from concurrent.futures import ProcessPoolExecutor, as_completed
import math
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
import day_replay                                             # noqa: E402
from ptid.method import model as model_module                 # noqa: E402
from ptid.method.sets import laminar                          # noqa: E402
from ptid.runs import probe_cert as P                         # noqa: E402
from ptid.runs.node_study import read_rows, write_row         # noqa: E402

PARTS = ("p", "phipi", "n", "mdelta", "phalf")


def parts_of(keep):
    if keep == "all":                                       # the frozen w_R: phalf replaces p, it is not a part of it
        return set(PARTS)-{"phalf"}
    if keep == "none":
        return set()
    out = set(keep.split("+"))
    assert out <= set(PARTS), keep
    return out


def weights_from(keep):
    def weights(trees, lead, H, delta, n, rate=None, hours=24, reach=None):
        assert P.WEIGHTS == "accuracy" and P.A_R == "one" and P.PI == "decided" and P.PHI
        phi = P.probing_settles(H, lead, delta, reach, hours)
        out = {}
        for k, (p, pi) in P.odds(H, lead, delta, rate, hours).items():
            w = 1.
            if "p" in keep:
                w *= 2*p
            if "phalf" in keep:                               # p_R with half the gap
                w *= 2/(1+math.exp(min(50., (H[k]-H[lead])/2)))
            if "phipi" in keep:
                w *= max(0., phi[k]-pi)
            if "n" in keep:
                w /= n
            if "mdelta" in keep:
                w *= P.M/max(delta[k], .1)
            out[k] = w
        return out
    return weights


def job(row, k, keep, hours):
    assert model_module.P_S == 2, model_module.P_S       # the frozen line price on every feeder
    P.HALF_GAP = False                                    # the first freeze's day (its order rates feed phi_R), whose
    P.question_weights = weights_from(parts_of(keep))    # weights the parts rebuild (HG-W is KEEP=phalf)
    r = day_replay.job(row, k, hours)
    return keep, dict(r, weight_parts=keep, replay=r["replay"]+f"; w_R from the parts {keep} (weight_parts.py)")


def out_name(out, keep):
    return out[:-len(".jsonl")]+f"_{keep}.jsonl"


def picks(name, feeders):
    return feeders == ["all"] or any(f"_{x}_" in name+"_" for x in feeders)


if __name__ == "__main__":
    argv, days = sys.argv[1:], 0
    if "--days" in argv:
        i = argv.index("--days")
        days, argv = int(argv[i+1]), argv[:i]+argv[i+2:]
    rows_file, out, workers, feeders = argv[0], argv[1], int(argv[2]), argv[3].split(",")
    keeps = [k.partition(":") for k in argv[4].split(";")]
    first = argv[5].split(",") if len(argv) > 5 else []
    for keep, _, _ in keeps:
        parts_of(keep)
    jobs, crossing = [], set()
    for rank, (keep, _, only) in enumerate(keeps):
        done = {r["feeder"] for r in read_rows(out_name(out, keep))}
        for r in read_rows(rows_file):
            if r["feeder"] in done or "1" not in r["splits"] or not picks(r["feeder"], feeders) \
                    or (only and not picks(r["feeder"], only.split(","))):
                continue
            if day_replay.hours_of(r, 1, days) is None:
                raise SystemExit(f"{r['feeder']}: the case's length is not in the row: give --days")
            if not laminar(r["splits"]["1"]["start"]["tree"]):     # a crossing start tree: no network, not replayed
                crossing.add(r["feeder"])
                continue
            jobs.append((r, keep, (not (first and picks(r["feeder"], first)), rank,
                                   -int(r["feeder"].split("_n")[1].split("_")[0]))))
    if crossing:
        print("abandoned (crossing start tree):", ", ".join(sorted(crossing)), flush=True)
    jobs = [(r, keep) for r, keep, _ in sorted(jobs, key=lambda j: j[2])]
    print(f"{len(jobs)} days to replay -> {out_name(out, 'KEEP')}", flush=True)
    with ProcessPoolExecutor(workers) as pool:
        for job_ in as_completed([pool.submit(job, r, 1, keep, day_replay.hours_of(r, 1, days)) for r, keep in jobs]):
            keep, r = job_.result()
            write_row(Path(out_name(out, keep)), r)
            S = r["splits"]["1"]
            d = S["days"][0]
            print(f"{keep} {r['feeder']}: found {d['found']} certified {d['certified']} wrong {d['wrong']} "
                  f"{d['cost']:.0f} CNY, {S['seconds']/60:.0f} min", flush=True)
