"""The Flynn et al. (2023) passive baseline (ptid.runs.flynn; spec experiments/node_miqp/diagnostics/flynn_spec.md) and
the invariance of the passive baselines that existed before it (park, rg, nj, rnj in passive_baselines.run_baseline,
and builders.builder_trees' nine trees): their outputs on fixed inputs are compared with a golden file written at the
code before passive_baselines.py was edited (write_golden below; never rewritten). No case is built here: every input
is drawn from seeded numpy or computed by our own power flow on hand-made feeders.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from ptid.method import builders
from ptid.runs import passive_baselines as pb

GOLDEN = Path(__file__).resolve().parent/"golden"/"passive_baselines_96071c4.json"
GOLDEN_METHODS = ("park", "rg", "nj", "rnj")


# ------------------------------------------------------------------ fixed inputs
def random_tree(rng, n, trunk=True, scale=.05):
    """A random rooted tree over meters 0..n-1: every hidden junction has 2 to 4 children, meters are leaves.
    Returns (edges (parent, child, length) with the root -1, meters 0..n-1, hidden -2, -3, ...; the true lines)."""
    edges, lines, nxt = [], [], [-2]

    def build(meters, parent):
        k = int(rng.integers(2, min(4, len(meters))+1))
        cut = np.sort(rng.choice(np.arange(1, len(meters)), k-1, replace=False))
        for group in np.split(np.asarray(meters), cut):
            length = float(scale*rng.uniform(.5, 1.5))
            if len(group) == 1:
                edges.append((parent, int(group[0]), length))
                continue
            h = nxt[0]
            nxt[0] -= 1
            edges.append((parent, h, length))
            lines.append(tuple(sorted(int(i) for i in group)))
            build([int(i) for i in group], h)
    meters = [int(i) for i in rng.permutation(n)]
    if trunk:
        top = nxt[0]
        nxt[0] -= 1
        edges.append((-1, top, float(scale*rng.uniform(.3, 1.))))
        build(meters, top)
    else:
        build(meters, -1)
    return edges, sorted(C for C in lines if 1 < len(C) < n)


def shared_matrix(edges, n):
    """S_ij = the length of the shared part of the root's paths to meters i and j (its diagonal: the depths)."""
    parent = {c: (p, length) for p, c, length in edges}
    paths = []
    for i in range(n):
        path, node = {}, i
        while node != -1:
            p, length = parent[node]
            path[node] = length
            node = p
        paths.append(path)
    S = np.zeros((n, n))
    for i in range(n):
        for j in range(n):
            S[i, j] = sum(length for node, length in paths[i].items() if node in paths[j])
    return S


def linear_feeder(seed, n, T, noise):
    """Hourly P, Q (pu), Y = V0^2 - V^2 and V0^2 of a random tree under the linear model V = V0 - R P - X Q, with
    relative noise on the drops; drawn from seeded numpy only."""
    rng = np.random.default_rng(seed)
    edges, lines = random_tree(rng, n)
    R = shared_matrix(edges, n)
    X = .4*R
    t = np.arange(T)
    day = np.sin(2*np.pi*(t/24-.3))
    mean = .004*rng.uniform(.6, 1.4, n)
    P = mean*np.clip(1+.3*day[:, None]+.3*rng.normal(size=(T, n)), .1, 3.)
    Q = .3*P+.05*mean*rng.normal(size=(T, n))
    v0 = 1.02+.002*day+.001*rng.normal(size=T)
    drop = (P@R+Q@X)*(1+noise*rng.normal(size=(T, n)))
    return dict(P=P, Q=Q, Y=v0[:, None]**2-(v0[:, None]-drop)**2, V0sq=v0**2, lines=lines)


def golden_inputs():
    """name -> (P, Q, Y, V0sq): passive_baselines.selfcheck's feeder (its own construction), two noisy linear random
    trees, Park's fixed-power-factor control and a nonpositive squared voltage."""
    n, samples = 5, 192
    truth = {(0, 1), (2, 3, 4), (3, 4)}
    R = np.diag([.12, .09, .10, .11, .12])
    for group, resistance in zip(sorted(truth), (.06, .07, .05)):
        R[np.ix_(group, group)] += resistance
    X = .25*R
    rng = np.random.default_rng(20261128)
    raw = rng.normal(size=(samples, 2*n))
    u, _ = np.linalg.qr(raw-raw.mean(0))
    P = .001+.0001*u[:, :n]
    Q = .0003+.0001*u[:, n:]
    v0 = np.ones(samples)
    drop = P@R+Q@X
    out = dict(selfcheck=(P, Q, v0[:, None]**2-(v0[:, None]-drop)**2, v0**2))
    for name, args in dict(tree10=(20261218, 10, 120, 2e-3), tree14=(20261219, 14, 192, 5e-3)).items():
        d = linear_feeder(*args)
        out[name] = (d["P"], d["Q"], d["Y"], d["V0sq"])
    out["fixed_pf"] = (P, .25*P, out["selfcheck"][2], v0**2)
    Pt, Qt, Yt, Vt = out["tree10"]
    Yt = Yt.copy()
    Yt[3, 2] = 2.
    out["nonpositive"] = (Pt, Qt, Yt, Vt)
    return out


def plain(x):
    """JSON-ready with every float as its repr (exact comparison) and tuples as lists."""
    if isinstance(x, dict):
        return {str(k): plain(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [plain(v) for v in x]
    if isinstance(x, np.ndarray):
        return plain(x.tolist())
    if isinstance(x, (bool, np.bool_)):
        return bool(x)
    if isinstance(x, (int, np.integer)):
        return int(x)
    if isinstance(x, (float, np.floating)):
        return "float:"+repr(float(x))
    return x


def golden_outputs():
    """The outputs to compare: run_baseline for park, rg, nj, rnj (status, tree, error, diagnostics; never seconds) on
    every input, and builder_trees' nine trees on the three valid inputs."""
    out = {}
    for name, (P, Q, Y, V0sq) in golden_inputs().items():
        for method in GOLDEN_METHODS:
            r = pb.run_baseline(method, P, Q, Y, V0sq)
            out[f"{name}/{method}"] = plain({k: r.get(k) for k in ("method", "status", "tree", "error", "diagnostics")})
        if name in ("selfcheck", "tree10", "tree14"):
            out[f"{name}/builder_trees"] = plain(builders.builder_trees(P, Q, Y, V0sq))
    return out


def write_golden(commit):
    """Write the golden file once (refuses to overwrite): run at the code before passive_baselines.py was edited."""
    if GOLDEN.exists():
        raise SystemExit(f"{GOLDEN.name} exists: the golden file is never rewritten")
    import hashlib
    files = {p: hashlib.sha256((Path(pb.__file__).resolve().parents[1]/p).read_bytes()).hexdigest()
             for p in ("runs/passive_baselines.py", "method/builders.py")}
    GOLDEN.parent.mkdir(parents=True, exist_ok=True)
    GOLDEN.write_text(json.dumps(dict(written_at=commit, sha256=files, outputs=golden_outputs()), indent=1)+"\n",
                      encoding="utf-8", newline="\n")


def test_existing_passive_baselines_bit_identical():
    """park, rg, nj, rnj and the nine builder trees give exactly the golden outputs (status, trees, errors and every
    diagnostic, floats compared by repr), and passive_baselines' own selfcheck still passes."""
    golden = json.loads(GOLDEN.read_text(encoding="utf-8"))["outputs"]
    now = golden_outputs()
    assert sorted(now) == sorted(golden)
    for key in golden:
        assert now[key] == golden[key], key
    assert pb.selfcheck()["passed"]


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("--write-golden", metavar="COMMIT", required=True)
    write_golden(parser.parse_args().write_golden)
    print("written", GOLDEN.name)
