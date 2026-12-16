"""Recover the required Topo modules and the historical choices at a fixed commit."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess

HERE = Path(__file__).resolve().parent
CONFIG = json.loads((HERE / "config.json").read_text(encoding="utf8"))
REV = CONFIG["topo_commit"]
DEST = HERE / "vendor"
LOCK = HERE / "source_lock.json"
MODULES = ("__init__", "cases/__init__", "cases/paths", "cases/physics",
           "runs/__init__", "runs/node_probe", "runs/node_study", "runs/node_probe_roots",
           "method/__init__", "method/anchors", "method/builders", "method/identify",
           "method/labels", "method/miqp", "method/model", "method/probe", "method/search",
           "method/sets")
ARCHIVE = "experiments/node_miqp/probe_roots.jsonl"


def digest(data):
    return hashlib.sha256(data).hexdigest()


def read(name, study):
    if study:
        raw = (study / name).read_bytes()
    else:
        raw = subprocess.check_output(["git", "show", f"{REV}:topology_study/{name}"], cwd=HERE)
    return raw.replace(b"\r\n", b"\n")


def starts(raw):
    """Extract observations and case keys only. Do not export replay outcomes."""
    selected = {}
    for line in raw.splitlines():
        row = json.loads(line)
        f = row["feeder"]
        if (f["excitation"] != .10 or f["v_noise"] != .0005
                or f["seed"] not in CONFIG["n6_seeds"] or f["r_shared"] not in (0, .004)):
            continue
        key = f'{f["seed"]}-{round(f["r_shared"]*1000)}'
        if key in selected or row["start"]["decision"] != "open":
            raise ValueError(f"Unexpected N6 record {key}")
        selected[key] = {k: row["start"][k] for k in ("line", "gain", "decision")}
    if len(selected) != 2 * len(CONFIG["n6_seeds"]):
        raise ValueError("Incomplete N6 selection")
    return (json.dumps(selected, indent=2, sort_keys=True) + "\n").encode()


def check_vendor():
    lock = json.loads(LOCK.read_text(encoding="utf8"))
    if lock["commit"] != REV:
        raise ValueError("Locked Topo version does not match config")
    for name, expected in lock["inputs"].items():
        path = DEST / name
        if not path.is_file() or digest(path.read_bytes()) != expected:
            raise ValueError(f"Missing or unexpected {name}. Run python prepare.py in the full checkout.")
    return lock


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--study", type=Path, help="pinned topology_study directory instead of Git objects")
    args = parser.parse_args()
    if (DEST / "starts.json").exists() and args.study is None and LOCK.exists():
        check_vendor()
        print("Pinned inputs verified")
        return
    raw = read(ARCHIVE, args.study)
    files = {f"ptid/{mod}.py": read(f"ptid/{mod}.py", args.study) for mod in MODULES}
    files["starts.json"] = starts(raw)
    receipt = {"commit": REV, "archive": ARCHIVE, "archive_sha256_lf": digest(raw),
               "inputs": {name: digest(data) for name, data in files.items()}}
    if LOCK.exists():
        if receipt != json.loads(LOCK.read_text(encoding="utf8")):
            raise ValueError("Source mismatch. Expected the locked Topo snapshot.")
    else:
        if args.study is not None:
            raise ValueError("Create the initial source lock from the pinned Git objects.")
        LOCK.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n", encoding="utf8", newline="\n")
    for name, data in files.items():
        path = DEST / name
        path.parent.mkdir(exist_ok=True, parents=True)
        if path.exists() and path.read_bytes() != data:
            raise ValueError(f"Refusing to overwrite a modified input: {name}")
        path.write_bytes(data)
    check_vendor()
    print(f"Verified {len(files)} inputs from Topo {REV}")


if __name__ == "__main__":
    main()
