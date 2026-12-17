"""The pinned study source, read from git only (DESIGN.md sections 3 and 9.2): the generator and the checks never read
the working tree's ptid/ or standalone/, and never write into the repository.

    extract(rev) -> Path      `git archive <rev> <PATHS> | tar -x` into a new temp dir; returns its topology_study/
    source(rev)               the same as a context manager that removes the temp dir afterwards
    blobs(rev, path)          {path relative to `path`: bytes} of the blobs under a repository path at rev
"""
from __future__ import annotations

import contextlib
import io
import shutil
import subprocess
import tarfile
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parents[1]           # standalone_opt/
PATHS = ("topology_study/ptid", "topology_study/experiments/node_miqp/diagnostics", "topology_study/standalone")


def git(*args) -> bytes:
    """A read-only git command in this checkout; its stdout."""
    return subprocess.run(["git", "-C", str(HERE), *args], capture_output=True, check=True).stdout


def git_root() -> Path:
    return Path(git("rev-parse", "--show-toplevel").decode().strip())


def extract(rev, dest=None) -> Path:
    """The tree of `rev` (PATHS only) extracted into dest (default: a new temp dir); returns dest/topology_study."""
    out = Path(tempfile.mkdtemp(prefix=f"opt_src_{rev}_")) if dest is None else Path(dest)
    data = subprocess.run(["git", "-C", str(git_root()), "archive", "--format=tar", rev, *PATHS],
                          capture_output=True, check=True).stdout
    with tarfile.open(fileobj=io.BytesIO(data)) as tar:
        if hasattr(tarfile, "data_filter"):
            tar.extractall(out, filter="data")
        else:                                           # pragma: no cover (Pythons without extraction filters)
            tar.extractall(out)
    return out/"topology_study"


@contextlib.contextmanager
def source(rev):
    """extract(rev) for the duration of a with block."""
    tree = extract(rev)
    try:
        yield tree
    finally:
        shutil.rmtree(tree.parent, ignore_errors=True)


def blobs(rev, path) -> dict:
    """{name relative to path: bytes} of every blob under the repository path at rev (as stored, no eol change)."""
    path = path.rstrip("/")
    listing = git("ls-tree", "-r", "-z", "--full-tree", rev, "--", path+"/").split(b"\0")
    out = {}
    for entry in filter(None, listing):
        meta, name = entry.split(b"\t", 1)
        mode, kind, sha = meta.split()
        if kind != b"blob":
            continue
        rel = name.decode("utf-8")[len(path)+1:]
        out[rel] = git("cat-file", "blob", sha.decode())
    return out


def blob(rev, path) -> bytes:
    """One blob as stored at rev."""
    return git("show", f"{rev}:{path}")
