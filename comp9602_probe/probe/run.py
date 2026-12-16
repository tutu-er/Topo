"""Run and archive the two-candidate experiment without changing Topo inputs."""
import argparse
from collections import Counter
from contextlib import ExitStack
from datetime import datetime, timezone
import gzip
from hashlib import sha256
from importlib.metadata import version
import json
from pathlib import Path
import platform
import sys
from time import perf_counter
import traceback

import numpy as np
from scipy.optimize._highspy._core import _Highs
from threadpoolctl import threadpool_info, threadpool_limits

from prepare import HERE, CONFIG as CFG, check_vendor, digest
from .audit import history_check
from .certificates import check_counts
from .geometry import lower_formula, matching_witness, scale
from .model import build, make_case, make_design, roles, to_json
from .oracle import Separator
from .replay import draw_factors, physical, replay, truth_audit
from .screen import screen, structural_test, voltage_limits
from .solve import cutting, point, reference, round_plan, toy_check


def stamp():
    return datetime.now(timezone.utc).isoformat()


def dumps(obj):
    return json.dumps(obj, default=to_json, allow_nan=False, separators=(",", ":"))


def write_json(path, data):
    path.write_text(json.dumps(data, default=to_json, allow_nan=False, indent=2)+"\n", encoding="utf8")


def array_digest(values):
    hasher = sha256()
    for x in values:
        a = np.asarray(x, dtype="<f8", order="C")
        hasher.update(str(a.shape).encode())
        hasher.update(a.tobytes())
    return hasher.hexdigest()


def source_files():
    files = [HERE / f for f in ("config.json", "source_lock.json", "prepare.py", "PROTOCOL.md",
                               "requirements.txt")]
    files.extend(sorted((HERE / "probe").glob("*.py")))
    return {p.relative_to(HERE).as_posix(): digest(p.read_bytes().replace(b"\r\n", b"\n")) for p in files}


def manifest(args):
    return dict(start=stamp(), command="python -B -m probe.run --suite " + args.suite +
                (" --legacy" if args.legacy else "") + " --out <new-folder>",
                config=CFG, vendor=check_vendor(), sha256_lf=source_files(),
                python=sys.version, platform=platform.platform(),
                packages={p: version(p) for p in ("numpy", "scipy", "clarabel", "cvxpy",
                                                  "gurobipy", "matplotlib", "threadpoolctl")},
                scipy_highs=_Highs().version(),
                blas=[{k: v[k] for k in ("internal_api", "version", "num_threads")} for v in threadpool_info()],
                solvers={"master": "SciPy HiGHS dual simplex", "separation": "Clarabel direct",
                         "reference": "CVXPY epigraph with Clarabel", "history": "SciPy BVLS"},
                timing="Wall seconds. Each method includes model construction and bound checks, "
                       "excludes shared history, screening, rounding and AC replay. Replay uses common draws.")


def cases(suite):
    if suite == "pair":
        yield from [("small", 21, r) for r in (0, 6)]
        return
    if suite in ("all", "small"):
        for seed in CFG["small_seeds"]:
            for r in (0, 6):
                yield "small", seed, r
    if suite in ("all", "n6"):
        for seed in CFG["n6_seeds"]:
            for r in (0, 4):
                yield "n6", seed, r


def gate_specs(family, seed, suite):
    yield CFG["r_min_mohm"], "broad"
    if suite != "pair":
        yield CFG["r_min_mohm"], "tight"
        if family == "small" and seed == CFG["small_seeds"][0]:
            for floor in CFG["floors_mohm"]:
                if floor != CFG["r_min_mohm"]:
                    yield floor, "broad"


def design_specs(family, floor, mode, suite):
    primary = floor == CFG["r_min_mohm"]
    full = suite != "pair" and primary and mode == "broad" and family == "small"
    budgets = CFG["budgets_per_pair"] if full else [CFG["comparison_budget"]]
    for layout in (("B", "BC", "ABC") if family == "small" else ("B", "BC")):
        for b in budgets:
            yield layout, b, CFG["readings"]
        if primary and suite != "pair":
            yield layout, CFG["comparison_budget"], 1


def witness(z):
    return dict(x=z.x, vectors=z.vectors, lo=z.lo, hi=z.hi, status=z.status,
                repair=z.repair, seconds=z.seconds)


def plan(d, counts, sep):
    """Same worst-case oracle and nearest-count mapping for both policies."""
    n = CFG["trials"]
    check_counts(counts, d.costs, d.budget)
    w = counts / counts.sum()
    steps = round_plan(d, counts, n)
    continuous, integer = sep(counts), sep(steps)
    result = dict(numerators=counts, weights=w, continuous_cost=n*(d.costs @ w),
                  continuous_lo=continuous.lo, continuous_hi=continuous.hi,
                  counts=steps, cost=round(float(d.costs @ steps), 2),
                  integer_lo=integer.lo, integer_hi=integer.hi,
                  loss_lo=continuous.lo-integer.hi, loss_hi=continuous.hi-integer.lo,
                  continuous_witness=witness(continuous), integer_witness=witness(integer))
    return result, integer


def design_run(h, ds, menu, spec, geometry):
    layout, b, samples = spec
    ids = roles(h.inputs)
    sensors = tuple(ids["ABC".index(i)] for i in layout)
    d = make_design(h.trees, ds, menu, sensors, b, samples)
    # No oracle initialized at a simulated parameter, including in the reference.
    result = cutting(d)
    reference_data = reference(d)
    plug, fitted_value, point_s = point(d)
    sep = Separator(d)
    robust, zr = plan(d, result.counts, sep)
    baseline, zp = plan(d, plug, sep)
    g = scale(h.floor, samples)
    theory = lower_formula(layout, g, b) if len(menu) == 4 else None
    row = dict(layout=layout, sensors=sensors, budget_per_pair=b, total_budget=round(b*CFG["trials"], 2),
               samples=samples, lower=result.lo, upper=result.hi, gap=result.hi-result.lo,
               reason=result.reason, best_iteration=result.best_iteration, iterations=len(result.trace),
               solve_s=result.seconds, point_s=point_s, point_fitted_value=fitted_value,
               trace=result.trace, reference=reference_data, analytic_lower=theory,
               analytic_exact=bool(geometry and geometry["compatible"]),
               q_fit=d.q(d.anchor), robust=robust, point=baseline,
               design_sha=array_digest([d.F, d.shift, d.costs, d.budget]))
    return row, (zr, zp)


def replay_both(case, h, ac, menu, row, solutions, factors):
    label = case.validation_label()
    path_scores = {}
    for policy, z in zip(("robust", "point"), solutions):
        plan_data = row[policy]
        for name, decoder in (("closest", z), ("fitted", None)):
            result, scores = replay(h, ac, menu, roles(h.inputs), row["sensors"], plan_data["counts"],
                                    row["samples"], factors, decoder, label)
            plan_data[name] = result
            path_scores[f"{policy}_{name}"] = scores
    return path_scores


def validate_design(row):
    """Separate solve quality, independent value check and the analytic check."""
    tol = CFG["absolute_tolerance"]
    ref = row["reference"]
    L, U = row["lower"], row["upper"]
    if row["reason"] != "absolute_gap" or not 0 <= U-L <= tol:
        raise ArithmeticError("Unclosed master")
    if not (L-tol <= ref["value"] <= U+tol and L <= ref["upper"] <= U+tol):
        raise ArithmeticError(f"Reference disagreement [{L}, {U}] vs {ref['value']}, {ref['upper']}")
    if row["analytic_lower"] is not None:
        if row["analytic_lower"] > U+1e-10:
            raise ArithmeticError("Contradicts constructive lower bound")
        if row["analytic_exact"] and row["analytic_lower"] < L-1e-10:
            raise ArithmeticError("Contradicts analytical witness")
    for policy in ("robust", "point"):
        p = row[policy]
        for kind in ("continuous", "integer"):
            if p[f"{kind}_hi"]-p[f"{kind}_lo"] > tol:
                raise ArithmeticError("Inconclusive fixed-design bounds")
            if p[f"{kind}_lo"] > U:
                raise ArithmeticError("Feasible policy above global upper bound")


class Log:
    def __init__(self, out, stack):
        self.out = out
        self.handles = {}
        self.stats = Counter()
        for name in ("history", "gates", "designs", "paths", "failures"):
            stream = (gzip.open(out / f"{name}.jsonl.gz", "wt", encoding="utf8", compresslevel=5)
                      if name in ("designs", "paths") else (out / f"{name}.jsonl").open("w", encoding="utf8"))
            self.handles[name] = stack.enter_context(stream)

    def write(self, name, record):
        file = self.handles[name]
        file.write(dumps(record) + "\n")
        file.flush()
        self.stats[name] += 1

    def failed(self, context, error):
        self.write("failures", dict(context=context, error=str(error), traceback=traceback.format_exc()))
        print("FAILED", context, str(error)[:320], flush=True)


def run_case(key, args, log):
    family, seed, r = key
    t0 = perf_counter()
    case = make_case(*key)
    h = build(case.inputs, CFG["r_min_mohm"], legacy=args.legacy)
    receipt = history_check(case, h, args.legacy)
    data = case.inputs
    receipt.update(group=data.group, source_sha=array_digest([data.history[k] for k in sorted(data.history)]),
                   operating_sha=array_digest([h.p, h.q, h.v0sq, data.room_up, data.room_down]),
                   seconds=perf_counter()-t0)
    log.write("history", receipt)
    cache, noise = {h.floor: h}, {}
    for floor, mode in gate_specs(family, seed, args.suite):
        gate_id = f"{case.name}-{floor}-{mode}"
        try:
            if floor not in cache:
                cache[floor] = build(data, floor, model=h.model)
            gate(case, family, cache[floor], mode, gate_id, args, noise, log)
        except Exception as error:
            log.failed(gate_id, error)
    print(case.name, f"{perf_counter()-t0:.2f}s", dict(log.stats), flush=True)


def gate(case, family, h, mode, gate_id, args, noise, log):
    cap, ds = h.gate(mode)
    available = None not in roles(h.inputs)
    record = dict(id=gate_id, case=case.name, floor=h.floor, mode=mode, cap=cap,
                  scores=[t.score(t.fit) for t in h.trees],
                  score_gaps=[t.fit_gap for t in h.trees],
                  m=h.allowance(mode), available=available, compatible=ds is not None,
                  v_band=voltage_limits(h))
    if ds is None or not available:
        record["status"] = "score_excluded" if ds is None else "missing_actuator"
        record["truth"] = truth_audit(case, h, cap)
        log.write("gates", record)
        return
    t0 = perf_counter()
    menu, checks = screen(h, ds)
    record.update(screen=checks, screen_s=perf_counter()-t0)
    if menu is None:
        record["status"] = "baseline_screen_failed"
        record["truth"] = truth_audit(case, h, cap)
        log.write("gates", record)
        return
    geometry = matching_witness(h, ds, menu, CFG["readings"])
    record.update(geometry=geometry, status="ready",
                  domain_sha=array_digest(a for d in ds for a in (d.A, d.c, d.lo, d.hi, d.radius, d.anchor)),
                  structure=structural_test(h, ds, menu, CFG["readings"], CFG["comparison_budget"]))
    # Freeze every design for this gate before inspecting any AC validation output.
    batch = []
    for spec in design_specs(family, h.floor, mode, args.suite):
        layout, b, samples = spec
        run_id = f"{gate_id}-{layout}-{b:g}-{samples}"
        try:
            row, solutions = design_run(h, ds, menu, spec, geometry)
            row.update(id=run_id, gate_id=gate_id)
            validate_design(row)
            batch.append((row, solutions))
        except Exception as error:
            log.failed(run_id, error)
            if "row" in locals() and row.get("id") == run_id:
                log.write("designs", dict(row, status="check_failed"))
    ac = physical(case, h, menu)
    record.update(truth=truth_audit(case, h, cap), ac=ac.checks)
    log.write("gates", record)
    for row, solutions in batch:
        try:
            t0 = perf_counter()
            k = row["samples"]
            if k not in noise:
                noise[k] = draw_factors(case, roles(h.inputs), k)
            scores = replay_both(case, h, ac, menu, row, solutions, noise[k])
            row.update(replay_s=perf_counter()-t0, status="completed")
            log.write("paths", dict(id=row["id"], **scores))
        except Exception as error:
            row["status"] = "replay_failed"
            log.failed(row["id"], error)
        log.write("designs", row)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--suite", choices=("toy", "pair", "small", "n6", "all"), default="all")
    parser.add_argument("--out", type=Path, required=True, help="new or empty output directory")
    parser.add_argument("--legacy", action="store_true", help="extra audit against Topo's Gurobi fitter")
    args = parser.parse_args()
    args.out.mkdir(exist_ok=True, parents=True)
    if any(args.out.iterdir()):
        parser.error("Use an empty output folder so earlier logs remain available.")
    start = perf_counter()
    with threadpool_limits(limits=1), ExitStack() as stack:
        meta = manifest(args)
        write_json(args.out / "manifest.json", meta)
        log = Log(args.out, stack)
        try:
            rows = toy_check()
            write_json(args.out / "toy.json", rows)
            print("Scalar checks", [(r["case"], r["lo"], r["hi"]) for r in rows], flush=True)
        except Exception as error:
            log.failed("toy", error)
        for key in cases(args.suite):
            try:
                run_case(key, args, log)
            except Exception as error:
                log.failed(key, error)
        meta.update(end=stamp(), wall_s=perf_counter()-start, counts=dict(log.stats),
                    status="completed" if not log.stats["failures"] else "partial")
        if source_files() != meta["sha256_lf"]:
            meta["status"] = "source_changed"
        write_json(args.out / "manifest.json", meta)
        print(meta["status"], meta["counts"], meta["wall_s"], flush=True)
        if meta["status"] != "completed":
            raise SystemExit(1)


if __name__ == "__main__":
    main()
