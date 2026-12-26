"""Export the fixed PROP source, without data or run rows, from local Git."""
from __future__ import annotations

import argparse
import csv
import hashlib
import io
import os
import re
import stat
import subprocess
from collections import Counter
from pathlib import Path


COMMIT = "fbe496d0fef33a2b5684904307fad48b3c538ddb"
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
MANIFEST = HERE / "manifest.csv"
OUT = ROOT / "prop_study/local/code_snapshot"
STUDY = "topology_study/"
PACKAGES = {
    STUDY + "ptid/tests/": "tests",
    STUDY + "ptid/": "research",
    STUDY + "experiments/node_miqp/diagnostics/": "diagnostics",
    STUDY + "standalone/": "standalone",
    "rnj_wzzt_dr/identification/": "support",
    "rnj_wzzt_dr/physical/": "support",
    "rnj_wzzt_dr/readable/": "support",
}
EXTRA = {
    "environment.yml": "environment",
    "requirements.txt": "environment",
    "pyproject.toml": "environment",
    "rnj_wzzt_dr/__init__.py": "support",
    STUDY + "standalone/requirements.txt": "environment",
}
FIELDS = ("role", "path", "bytes", "git_blob", "sha256", "commit")


def role(path: str) -> str | None:
    if path in EXTRA:
        return EXTRA[path]
    if path.endswith(".py"):
        return next((value for prefix, value in PACKAGES.items() if path.startswith(prefix)), None)
    return None


def safe_name(name: str) -> None:
    for part in name.split("/"):
        if (not re.fullmatch(r"[a-zA-Z0-9_][a-zA-Z0-9_.-]*", part)
                or part.endswith(".")
                or re.fullmatch(r"(?i)(con|prn|aux|nul|com[1-9]|lpt[1-9])", part.split(".")[0])):
            raise ValueError(f"Unsafe Git path: {name!r}")


def git(repo: Path, *args: str, data: bytes | None = None) -> bytes:
    return subprocess.run(
        ["git", "--no-replace-objects", "-C", str(repo), *args],
        input=data, stdout=subprocess.PIPE, check=True,
        env={**os.environ, "GIT_NO_LAZY_FETCH": "1"},
    ).stdout


def read_sources(repo: Path) -> tuple[dict[str, bytes], str]:
    tree = git(repo, "ls-tree", "-r", "-z", COMMIT, "--", *PACKAGES, *EXTRA)
    members = {}
    folded = set()
    for entry in tree.split(b"\0"):
        if not entry:
            continue
        meta, name = entry.decode("utf-8").split("\t", 1)
        if not role(name):
            continue
        safe_name(name)
        mode, kind, oid = meta.split()
        if mode not in ("100644", "100755") or kind != "blob" or name.casefold() in folded:
            raise ValueError(f"Unexpected Git mode or path collision: {name}")
        members[name] = oid
        folded.add(name.casefold())
    if EXTRA.keys() - members.keys() or not all(any(n.startswith(p) for n in members) for p in PACKAGES):
        raise ValueError("Incomplete source tree")
    names = sorted(members)
    ids = "".join(members[n] + "\n" for n in names).encode("ascii")
    batch = io.BytesIO(git(repo, "cat-file", "--batch", data=ids))
    contents = {}
    table = io.StringIO(newline="")
    rows = csv.writer(table, lineterminator="\n")
    rows.writerow(FIELDS)
    for name in names:
        oid, kind, size = batch.readline().decode("ascii").split()
        payload = batch.read(int(size))
        check = hashlib.sha1(b"blob %d\0" % len(payload) + payload).hexdigest()
        if (kind != "blob" or oid != members[name] or oid != check
                or len(payload) != int(size) or batch.read(1) != b"\n"):
            raise ValueError(f"Invalid Git blob: {name}")
        contents[name] = payload
        rows.writerow((role(name), name, len(payload), oid, hashlib.sha256(payload).hexdigest(), COMMIT))
    if batch.read(1):
        raise ValueError("Unexpected Git output")
    return contents, table.getvalue()


def check_path(path: Path) -> None:
    # Reject junctions as well as symlinks, including dangling links.
    try:
        info = path.lstat()
    except FileNotFoundError:
        return
    if stat.S_ISLNK(info.st_mode) or getattr(info, "st_file_attributes", 0) & stat.FILE_ATTRIBUTE_REPARSE_POINT:
        raise ValueError(f"Refusing to follow a link: {path}")


def export(files: dict[str, bytes], dest: Path, verify_only: bool) -> None:
    dest = Path(os.path.abspath(dest))
    for path in [*reversed(dest.parents), dest]:
        check_path(path)
    if not dest.exists() and not verify_only:
        dest.mkdir(parents=True, exist_ok=False)
        for name, data in files.items():
            file = dest / name
            file.parent.mkdir(parents=True, exist_ok=True)
            with file.open("xb") as stream:
                stream.write(data)
    if not dest.is_dir():
        raise ValueError(f"Missing export: {dest}")
    seen = set()
    for path in dest.rglob("*"):
        check_path(path)
        if path.is_dir():
            continue
        name = path.relative_to(dest).as_posix()
        if name not in files or not path.is_file() or path.read_bytes() != files[name]:
            raise ValueError(f"Extra or modified file: {name}")
        seen.add(name)
    if files.keys() - seen:
        raise ValueError(f"Missing file: {min(files.keys() - seen)}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", type=Path, default=ROOT, help="Local repository containing the pinned commit")
    parser.add_argument("--output", type=Path, default=OUT, help="New directory or existing identical snapshot")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--verify", action="store_true", help="Read only, compare Git, manifest and export")
    mode.add_argument("--init-manifest", action="store_true", help="Create a missing manifest, never overwrite")
    args = parser.parse_args()
    files, text = read_sources(args.repo)
    if args.init_manifest:
        with MANIFEST.open("x", encoding="utf-8", newline="") as stream:
            stream.write(text)
    elif MANIFEST.read_text(encoding="utf-8") != text:
        raise ValueError("The checked-in manifest and Git blobs differ")
    else:
        export(files, args.output, args.verify)
    print(COMMIT, len(files), "files,", sum(map(len, files.values())), "bytes")
    print(dict(Counter(role(n) for n in files)))


if __name__ == "__main__":
    main()
