"""Run or re-audit the joint probe design, without changing the archived results."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import shutil
import subprocess
import sys
from time import perf_counter

ROOT = Path(__file__).resolve().parents[1]


def check_files(base):
    """Validate all packaged source, results and logs before an archive audit."""
    manifest = base/"SHA256SUMS.txt"
    names = set()
    for line in manifest.read_text(encoding="utf8").splitlines():
        digest, name = line.split("  ", 1)
        path = (base/name).resolve()
        if name in names or not path.is_relative_to(base) or sha256(path.read_bytes()).hexdigest() != digest:
            raise ValueError(f"Unexpected file or checksum for {name}")
        names.add(name)
    if not {"multi/results/curve.csv", "runs/multi/audit.json", "runs/frontier/curve.json.gz",
            "multi/results/reliability_check.json", "multi/results/sampling_primary.csv"} <= names:
        raise ValueError("Incomplete distribution")
    return len(names)


def main(args):
    start = perf_counter()
    dest = args.out.resolve()
    dest.mkdir(exist_ok=False, parents=True)
    recap = {"mode": "audit archive" if args.audit_only else "rerun", "jobs": []}
    old, hist = args.baseline or (ROOT/"runs/multi", ROOT/"runs/frontier")
    old, hist = old.resolve(), hist.resolve()
    compare = args.compare or args.audit_only
    if compare and (not (old/"audit.json").is_file() or not (hist/"curve.json.gz").is_file()):
        raise FileNotFoundError("This option requires the complete archived runs.")
    if args.audit_only and args.baseline is None:
        recap["verified_files"] = check_files(ROOT)
    raw, ext, tables = dest/"multi", dest/"frontier", dest/"tables"

    def run(*args):
        cmd = [sys.executable, "-B", *(str(a) for a in args)]
        label = args[1] if args[0] == "-m" else args[0]
        name = f"{len(recap['jobs'])+1:02d}-{label}.log"
        print(f"{label} -> {name}", flush=True)
        tick = perf_counter()
        with (dest/name).open("xb") as stream:
            result = subprocess.run(cmd, cwd=ROOT, stdout=stream, stderr=subprocess.STDOUT, check=False)
        recap["jobs"].append(dict(log=name, seconds=perf_counter()-tick, code=result.returncode))
        if result.returncode:
            raise RuntimeError(f"Job failed. Inspect {dest/name}")

    def job(module, *args):
        run("-m", "multi."+module, *args)

    run("prepare.py")
    run("-m", "pytest", "-q")
    if args.audit_only:
        raw = old
        ext.mkdir()
        for entry in hist.iterdir():
            if entry.name == "sweep.json" or entry.name.startswith("n6-"):
                shutil.copyfile(entry, ext/entry.name)
        job("audit", raw, dest/"audit.json")
        from .records import read
        from .reproduce import fingerprint
        if fingerprint(read(dest/"audit.json")) != fingerprint(read(raw/"audit.json")):
            raise ValueError("Archive audit results changed")
    else:
        job("experiment", raw/"local")
        job("benchmark", raw/"local", raw/"benchmark")
        job("perspective", raw/"perspective.json.gz")
        job("full", raw/"full")
        job("audit", raw, raw/"audit.json")
        job("sweep", raw, ext, "--workers", args.workers)
        if compare:
            job("reproduce", old, raw, dest/"replication.json")
    job("frontier_check", "check", ext, raw)
    job("summarize", raw, tables)
    job("examples", tables/"examples.json")
    job("frontier_check", "summarize", ext, tables)
    job("reliability", ext, raw, tables)
    job("reliability_check", tables, tables/"reliability_check.json")
    if compare:
        for name in ("reliability.json", "sampling.csv", "sampling_primary.csv", "reliability_check.json"):
            recorded = (ROOT/"multi/results"/name).read_bytes().replace(b"\r\n", b"\n")
            if recorded != (tables/name).read_bytes().replace(b"\r\n", b"\n"):
                raise ValueError("Finite-sample results differ: "+name)
        job("frontier_check", "compare", hist, ext, dest/"frontier-replication.json")
        job("check_claims", old, dest/"printed-claims.json", "--frontier", hist)
    if args.audit_only:
        # Only the archived run should reproduce exact timing columns.
        for original in sorted((ROOT/"multi/results").iterdir()):
            if original.suffix in (".json", ".csv"):
                new = tables/original.name
                if original.read_bytes().replace(b"\r\n", b"\n") != new.read_bytes().replace(b"\r\n", b"\n"):
                    raise ValueError(f"Published table differs: {new}")
    job("paper", "--results", tables, "--out", dest/"report", "--notes", dest/"notes")
    recap["seconds"] = perf_counter()-start
    recap["comparison_requested"] = compare
    recap["tables"] = sorted(p.name for p in tables.iterdir())
    with (dest/"completed.json").open("x", encoding="utf8") as f:
        json.dump(recap, f, indent=2, allow_nan=False)
    print(f"Passed. Receipt in {dest/'completed.json'}", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path, help="new directory for this attempt")
    parser.add_argument("--workers", type=int, default=1, choices=range(1, 5),
                        help="parallel histories only in the supplementary sweep")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--audit-only", action="store_true", help="audit saved evidence and reproduce printed tables")
    mode.add_argument("--compare", action="store_true", help="rerun and compare with both archives")
    parser.add_argument("--baseline", type=Path, nargs=2, metavar=("RUN", "FRONTIER"),
                        help="two archived directories outside the package")
    main(parser.parse_args())
