"""E2's margin (EXPERIMENTS.md): the decided step and the certificate at m = 2.3, 4.6 and 6.9 from stored rows of the
revised Algorithm 1, without running the search again.
  - The decided step: the tree before it (the arm's final lines and the lines the step dropped, `undecided`) is decided
    again at each m on the same data (node_probe2.decided).
  - The certificate: a found cabinet line is certified at m when its node flip test gap and its one-meter gap are both
    at least m (`cert_gaps`, in rows from 2026-12-02 on; gaps measured on the tree decided at 4.6).
Rows with a hidden source are skipped (their trees are over the meters and the load).
Run from topology_study:
    python -B experiments/node_miqp/diagnostics/margin_check.py ARM WORKERS ROWS [ROWS ...]
"""
from concurrent.futures import ProcessPoolExecutor
import sys

from ptid.method.sets import canonical
from ptid.runs import main_cases as mc
from ptid.runs.node_probe2 import decided
from ptid.runs.node_study import Simulator, model_of, read_rows

MARGINS = (2.3, 4.6, 6.9)


def job(args):
    fd, x = args
    f = mc.case_of(fd)
    model = model_of(Simulator(f).history())[0]
    pre = canonical([tuple(C) for C in x["tree"]]+[tuple(u["line"]) for u in x.get("undecided", [])])
    roots, true = [tuple(C) for C in f.root_lines()], set(canonical(f.truth()[0]))
    out = dict(case=f.name)
    for m in MARGINS:
        T, _ = decided(model, pre, margin=m)
        T = set(canonical(T))
        out[m] = dict(right=mc.right_paths(T, f)[0], n=f.n, found=sum(C in T for C in roots), cabinets=len(roots),
                      extra=len(T-true),
                      certified=None if "cert_gaps" not in x else
                      sum(bool(g) and g["node"] >= m and g["meter"] >= m for g in x["cert_gaps"]))
    return out


if __name__ == "__main__":
    arm, workers = sys.argv[1], int(sys.argv[2])
    rows = [(r["feeder"], r["arms"][arm]) for p in sys.argv[3:] for r in read_rows(p)
            if arm in r["arms"] and not r["feeder"].get("hidden")]
    with ProcessPoolExecutor(workers) as pool:
        res = list(pool.map(job, rows))
    print(f"arm {arm}, {len(res)} evaluations; the decided step and the certificate at each margin m")
    print("| m | right paths | cabinet lines found | certified | extra lines |")
    print("| ---: | ---: | ---: | ---: | ---: |")
    for m in MARGINS:
        tot = lambda k: sum(r[m][k] for r in res)
        cert = [r[m]["certified"] for r in res if r[m]["certified"] is not None]
        print(f"| {m} | {100*tot('right')/tot('n'):.1f}% | {tot('found')} of {tot('cabinets')} | "
              f"{sum(cert) if cert else '-'} | {tot('extra')} |")
