"""Reproduce, audit or compare the study from the comp9602_probe directory."""
from argparse import ArgumentParser
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
from time import perf_counter

from prepare import HERE, check_vendor

# Kept in order to avoid overlapping the timed benchmark with a sweep.
def build(base, workers=4):
    require_dir = Path(base).resolve()
    require_dir.mkdir(exist_ok=False, parents=True)
    env = os.environ.copy()
    for lib in ("OPENBLAS", "MKL", "OMP", "NUMEXPR", "VECLIB_MAXIMUM"):
        env[lib+"_NUM_THREADS" if lib != "VECLIB_MAXIMUM" else lib+"_THREADS"] = "1"
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    base = require_dir
    check_vendor()
    commands = [
        ["-m", "probe.run", "--suite", "all", "--out", base/"binary"],
        ["verify.py", base/"binary"],
        ["-m", "multi.full", base/"full"],
        ["-m", "multi.sweep", base, base/"sweep", "--workers", workers],
        ["-m", "joint.grid", base/"grid"],
        ["-m", "joint.grid_check", base/"grid", base/"grid_check.json"],
        ["-m", "joint.horizon", base],
        ["-m", "joint.packing", base],
        ["-m", "joint.replay", base],
        ["-m", "joint.focus", base],
        ["-m", "joint.audit", base, base/"audit.json"],
        ["-m", "joint.benchmark", base],
        ["-m", "joint.exponential", base],
        ["-m", "joint.resources", base],
        ["-m", "joint.trade", base],
    ]
    for cmd in commands:
        t = perf_counter()
        print("Start", cmd[1], flush=True)
        subprocess.run([sys.executable, "-B", "-X", "utf8", *map(str, cmd)],
                       cwd=HERE, env=env, check=True)
        print("Completed", cmd[1], f"{perf_counter()-t:.2f}s", flush=True)


def audit(base):
    from threadpoolctl import threadpool_limits
    from verify import rebuild
    from multi.algebra import require
    from multi.records import read
    from .grid_check import check_grid
    from .audit import audit as physical
    from .benchmark import audit as timing
    from .resources import resource_study
    from .exponential import study
    from .trade import trade
    from .horizon import verify_horizon
    with threadpool_limits(limits=1):
        check_vendor()
        result = rebuild(base/"binary")
        require(result["tally"] == read(base/"binary/verification.json")["tally"], "Binary baseline")
        print("Binary controls", result["tally"], flush=True)
        require(check_grid(base/"grid") == read(base/"grid_check.json"), "Continuous control")
        print("All continuous bounds repriced", flush=True)
        require(timing(base) == read(base/"timing/check.json"), "Timing controls")
        print("All Newton and ablation bounds repriced", flush=True)
        study(base, True)
        resource_study(base, True)
        trade(base, True)
        verify_horizon(base)
        data = physical(base)
        require(science(data) == science(read(base/"audit.json")), "Raw physical check")
        print("All checks passed", data, flush=True)


def science(x, key=""):
    """Remove timing fields, including those inside compact numeric traces."""
    if isinstance(x, dict):
        return {k: science(v, k) for k, v in x.items() if
                k not in {"os", "python", "threads", "workers"} and
                not k.endswith(("_s", "seconds"))}
    if isinstance(x, list):
        if key == "trace" and x and isinstance(x[0], list) and len(x[0]) == 7:
            return [v[:4]+v[5:] for v in x]
        if key == "repeats" and x and isinstance(x[0], list) and len(x[0]) == 5:
            return [v[1:] for v in x]
        return [science(v) for v in x]
    return x


def digest(path):
    from multi.records import read
    value = json.dumps(science(read(path)), sort_keys=True, ensure_ascii=False,
                       allow_nan=False, separators=(",", ":"))
    return hashlib.sha256(value.encode("utf8")).hexdigest()


def compare(first, second):
    from verify import compare as baseline
    from multi.algebra import require

    def inventory(base):
        return sorted(p.relative_to(base).as_posix() for p in base.rglob("*") if p.is_file()
                      and p.relative_to(base).parts[0] != "binary" and
                      p.name.endswith((".json", ".json.gz")))
    a = inventory(first)
    b = inventory(second)
    require(a == b and len(a) > 150, "Mismatched run files")
    fingerprints = {}
    errors = []
    for name in a:
        v = digest(first/name)
        fingerprints[name] = v
        w = digest(second/name)
        if v != w:
            errors.append(dict(name=name, original=v, replica=w))
    return dict(baseline=baseline(first/"binary", second/"binary"), records=len(a),
                scientific=fingerprints, differences=errors)


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest="command", required=True)
    full = sub.add_parser("run")
    full.add_argument("out", type=Path)
    full.add_argument("--workers", type=int, choices=range(1, 5), default=4)
    review = sub.add_parser("audit")
    review.add_argument("runs", type=Path)
    pair = sub.add_parser("compare")
    pair.add_argument("primary", type=Path)
    pair.add_argument("replica", type=Path)
    pair.add_argument("out", type=Path)
    args = p.parse_args()
    if args.command == "run":
        build(args.out, args.workers)
    elif args.command == "audit":
        audit(args.runs)
    else:
        from multi.records import save
        res = compare(args.primary, args.replica)
        save(args.out, res)
        print(res["baseline"], res["records"], res["differences"])
        if res["differences"]:
            raise SystemExit(1)
