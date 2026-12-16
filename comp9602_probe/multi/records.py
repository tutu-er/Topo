"""Small immutable run records. Each run directory owns its inputs and software hashes."""
import gzip
import hashlib
from importlib import metadata
import json
from pathlib import Path
import platform
import sys
from time import perf_counter

from threadpoolctl import threadpool_info
from prepare import CONFIG, HERE, check_vendor
from probe.model import make_case, to_json

from .algebra import require

BUDGETS = (18, 36, 80, 156)
CHANNELS = (1, 2)
REPLAYS = ((36, 1), (36, 2), (156, 2))
POLICIES = ("robust", "point", "lead", "balanced")


def cases(folder):
    for kind, levels in [("small", (0, 6)), ("n6", (0, 4))]:
        for seed in CONFIG[kind+"_seeds"]:
            for level in levels:
                case = make_case(kind, seed, level)
                path = folder/(case.name+".json.gz")
                yield case, path


def digest(file):
    return hashlib.sha256(file.read_bytes().replace(b"\r\n", b"\n")).hexdigest()


def inputs(files):
    check_vendor()
    names = ["prepare.py", "source_lock.json", "config.json", "requirements.txt", "box_check.py"]
    names += [str(p.relative_to(HERE).as_posix()) for p in sorted((HERE/"probe").glob("*.py"))]
    names += ["multi/"+p for p in ("__init__.py", "PROTOCOL.md", "algebra.py", "feeders.py",
                                   "records.py", "reference.py", "schedules.py", "solve.py", *files)]
    return {name: digest(HERE/name) for name in names}


def save(path, value):
    data = (json.dumps(value, ensure_ascii=False, allow_nan=False, default=to_json,
                       separators=(",", ":"))+"\n").encode("utf8")
    with path.open("xb") as f:
        f.write(gzip.compress(data, compresslevel=6, mtime=0) if path.suffix == ".gz" else data)


def read(path):
    data = path.read_bytes()
    return json.loads(gzip.decompress(data) if path.suffix == ".gz" else data)


def run(folder, files, job):
    start = perf_counter()
    folder = Path(folder)
    folder.mkdir(exist_ok=False, parents=True)
    packages = [p.split("==")[0] for p in (HERE/"requirements.txt").read_text().splitlines() if p]
    info = dict(lock=CONFIG["topo_commit"], software=inputs(files), python=sys.version,
                os=platform.platform(), versions={p: metadata.version(p) for p in packages},
                threads=[(p["internal_api"], p["num_threads"]) for p in threadpool_info()])
    save(folder/"environment.json", info)
    failures, completed = [], []
    for case, path in cases(folder):
        t0 = perf_counter()
        try:
            rows, text = job(case)
            save(path, dict(case=case.name, seconds=perf_counter()-t0, **rows))
            completed.append(case.name)
            print(f"{case.name} {perf_counter()-t0:.2f}s  {text}", flush=True)
        except Exception as error:
            import traceback
            failures.append(dict(name=case.name, error=repr(error)))
            traceback.print_exc()
    require(inputs(files) == info["software"], "Source changed during experiment")
    save(folder/"status.json", dict(seconds=perf_counter()-start, completed=completed, failures=failures))
    require(len(completed) == 24 and not failures, f"Incomplete run: {failures}")
