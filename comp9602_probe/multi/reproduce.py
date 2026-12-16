"""Compare two audited runs. Wall times, machine IDs and library paths are not scientific data."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

from .algebra import require
from .records import read, save


def scientific(obj):
    if isinstance(obj, dict):
        return {k: scientific(v) for k, v in obj.items() if not k.endswith("_s") and k not in
                ("seconds", "times", "threads", "os", "python")}
    if isinstance(obj, list):
        return [scientific(x) for x in obj]
    return obj


def fingerprint(value):
    return sha256(json.dumps(scientific(value), ensure_ascii=False, sort_keys=True,
                             separators=(",", ":"), allow_nan=False).encode()).hexdigest()


def compare(first, second):
    names = read(first/"local/status.json")["completed"]
    require(len(names) == 24, "Reference grid")
    files = ["perspective.json.gz", "audit.json"]
    for study in ["local", "full", "benchmark"]:
        files.append(study+"/status.json")
        if study != "benchmark":
            files.append(study+"/environment.json")
        files.extend(f"{study}/{case}.json.gz" for case in names)
    matches, issues = {}, []
    for path in files:
        a, b = (fingerprint(read(root/path)) for root in (first, second))
        matches[path] = a
        if a != b:
            issues.append(dict(file=path, primary=a, repeat=b))
    return dict(files=len(files), different=issues, scientific_sha256=matches)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("first", type=Path)
    ap.add_argument("second", type=Path)
    ap.add_argument("receipt", type=Path)
    options = ap.parse_args()
    res = compare(options.first, options.second)
    save(options.receipt, res)
    require(not res["different"], f"Investigate {res['different']}")
    print("All", res["files"], "non-timing records matched")
