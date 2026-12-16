"""Paired timing of the two cutting algorithms and independent mixed-dual checks."""
import argparse
from pathlib import Path
from time import perf_counter

from threadpoolctl import threadpool_info

from .algebra import construct, family, menu, proper, require
from .orbits import conic_dual, exchange, reduce_design
from .records import BUDGETS, CHANNELS, inputs, read, save
from .solve import solve


def bench(record, trials):
    # No replay label or fitted values enter the projected model.
    data = record["model"]
    d, lead = data["d"], data["lead"]
    active = sorted(map(int, data["devices"]))
    require(all(x["status"] == "covered" for x in data["trees"].values()), "Projection not tight")
    tick = perf_counter()
    g = construct(family(d, lead), menu(d, active))
    build_s = perf_counter()-tick
    tick = perf_counter()
    r = reduce_design(d, lead, active)
    compressed_s = perf_counter()-tick
    tick = perf_counter()
    require(list(g.groups) == list(map(int, data["trees"])), "Candidate order")
    r.verify(g)
    audit_s = perf_counter()-tick
    jobs = []
    for i, row in enumerate(record["solutions"]):
        b, k = row["b"], row["k"]
        ref = conic_dual(r, b, k)
        times = []
        for j in range(trials):
            if (i+j) % 2:
                u, v = solve(g, b, k), exchange(r, b, k)
            else:
                v, u = exchange(r, b, k), solve(g, b, k)
            intervals = [row["robust"], u, v, ref]
            require(max(x["lower"] for x in intervals) <= min(x["upper"] for x in intervals),
                    "Conflicting certificate intervals")
            require(u["design"] == row["robust"]["design"] and
                    u["witness"] == row["robust"]["witness"], "Full repeat mismatch")
            if j:
                require(v["design"] == first["design"] and v["witness"] == first["witness"],
                        "Reduced repeat mismatch")
            else:
                first = v
            times.append([u["seconds"], v["seconds"]])
        jobs.append(dict(b=b, k=k, exchange=first, conic=ref, times=times))
    return dict(case=record["case"], actions=len(g.actions), pairs=len(g.pairs),
                columns=len(r.actions), rows=len(r.A), build_s=build_s, reduced_s=compressed_s,
                audit_s=audit_s, results=jobs)


def main(local, out, trials=3):
    start = perf_counter()
    out.mkdir(exist_ok=False, parents=True)
    hashes = inputs(["orbits.py", "benchmark.py", "FOLLOWUP.md"])
    require(trials >= 1 and read(local/"status.json")["failures"] == [], "Invalid run")
    solve(construct(proper(3), menu(3, [0, 2])), 36, 1)
    table = reduce_design(3, 3, [0, 2])
    exchange(table, 36, 1)
    conic_dual(table, 36, 1)
    done = []
    for name in read(local/"status.json")["completed"]:
        rec = bench(read(local/(name+".json.gz")), trials)
        require(len(rec["results"]) == len(BUDGETS)*len(CHANNELS), "Incomplete grid")
        save(out/(name+".json.gz"), rec)
        done.append(name)
        print(name, rec["columns"], rec["rows"], max(x["conic"]["gap"] for x in rec["results"]),
              [x["conic"]["status"] for x in rec["results"] if x["conic"]["status"] != "optimal"],
              flush=True)
    require(len(done) == 24 and inputs(["orbits.py", "benchmark.py", "FOLLOWUP.md"]) == hashes,
            "Completeness or source drift")
    save(out/"status.json", dict(software=hashes, trials=trials, completed=done,
                                 seconds=perf_counter()-start,
                                 threads=[(p["internal_api"], p["num_threads"])
                                          for p in threadpool_info()]))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("local", type=Path)
    ap.add_argument("out", type=Path)
    ap.add_argument("--trials", type=int, default=3)
    args = ap.parse_args()
    main(args.local, args.out, args.trials)
