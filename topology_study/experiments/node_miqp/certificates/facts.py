"""The true lines of every case in the run archive, for audit.py: OUT.json = {case: {n, truth, roots}}. Builds each case from its name; no data, no search.

    python -B facts.py main|real|merged|screened RUNS OUT.json

main: the 96 + 48 synthetic cases; real: the real feeders with every customer; merged: RF2's cases, whose lines under 0.5 (F36 also 1.0) milliohm are not counted (key "F36|0|8|1"); screened: the real feeders
without inactive customers. Each kind needs the code its runs were made with (the environments are in AUDIT.md). roots: the true junction lines in the order of the runs' answers."""
import json
import re
import sys
from pathlib import Path


def names(runs, want):
    out = set()
    for p in [*Path(runs).glob("PIPE/*/jobs/*/row.json"), *Path(runs).glob("PIPE/*/jobs/*/st*.jsonl"), *Path(runs).glob("PIPE/*/jobs/*/day.jsonl"), *Path(runs).glob("ROB/rows.jsonl"),
              *Path(runs).glob("E2P/*.jsonl"), *Path(runs).glob("RF_repaired/rows.jsonl")]:
        with open(p, encoding="utf-8") as fh:
            for z in fh:
                out |= set(re.findall(r'"(main_edp_(?:dev|feeder)_\w+?_\d_n\d+_s\d+)"', z))
    return sorted(k for k in out if want(k))


def main(kind, runs, out):
    if kind == "merged":
        import rf2_job as J
        import rf_cases as C
        F = {f"{x}|{k}|{d}|{ohm:g}": C.make(x, k, d, 0, ohm*1e-3) for x, k, d, ohm in J.cases()}
    elif kind == "main":
        import collect as C
        F = {k: C.case(k) for k in names(runs, lambda k: "_dev_" in k)}
    elif kind == "real":
        import collect as C
        import readout as Q
        Q.feeders()
        F = {k: C.case(k) for k in names(runs, lambda k: re.search(r"_feeder_F(\d+|IEEE)_\d", k))}
    else:
        import sf_tool
        sf_tool.install()
        from ptid.runs import screened_case as SC
        F = {k: SC.make(k.split("_")[3], 81, int(k.split("_")[4])) for k in names(runs, lambda k: re.search(r"_feeder_F\d+S", k))}
        assert all(f.name == k for k, f in F.items())
    q = {k: dict(n=f.n, truth=[list(map(int, L)) for L in f.truth()[0]], roots=[list(map(int, L)) for L in f.root_lines()]) for k, f in F.items()}
    Path(out).write_text(json.dumps(q), encoding="utf-8")
    print(kind, len(q), "cases")


if __name__ == "__main__":
    main(*sys.argv[1:4])
