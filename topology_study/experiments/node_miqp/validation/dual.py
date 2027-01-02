"""Is the reported tree of a probing day the DUAL result? The rule of the method itself on the stored full-precision scores. Plain Python.

The day end DUAL makes two last searches with PROP's limits: N from new trees and L from the day's final Leader. Rule (leader_fixed.job_dual): L is the result if H_L < H_N - 1e-9, else N. So a tie keeps N.
`why` holds H, H_N and H_L with 3 decimals for reading; the scores that decide are runs["N:every"]["H"] and runs["L:every"]["H"]. Until 2026-12-31 the check used the rounded ones with a slack of 0.001, which could have
passed a wrong choice between two trees closer than that. No stored day has such a pair (the closest two different trees: see `main`)."""

from .tolerances import DUAL_TIE, STORED


class Wrong(Exception):
    """A day end whose reported tree is not the DUAL result."""


lines = lambda T: sorted({tuple(sorted(map(int, C))) for C in T})


def choose(H_N, H_L):
    """The rule: which of the two searches gives the result."""
    return "L" if H_L < H_N-DUAL_TIE else "N"


def check(e, where=""):
    """The path ('N' or 'L') of a day end whose result is right; raises `Wrong` otherwise. Nothing is taken from the rounded numbers except that they are the rounded ones."""
    R, w, T = e["runs"], e["why"]["D"], e["trees"]
    H = {q: R[f"{q}:every"]["H"] for q in "NL"}
    bad = [f"H_{q} is {h!r}, not a full-precision number" for q, h in H.items() if not isinstance(h, float)]
    if bad:
        raise Wrong(f"{where}: {'; '.join(bad)}")
    path = choose(H["N"], H["L"])
    if w["path"] != path:
        bad.append(f"path {w['path']} is reported, {path} has the lower score (H_N {H['N']!r}, H_L {H['L']!r})")
    if lines(T["D"]) != lines(T[f"{path}:every"]):
        bad.append(f"the reported tree is not the tree of search {path}")
    bad += [f"the tree of search {q} is stored in two forms" for q in "NL" if "tree" in R[f"{q}:every"] and lines(R[f"{q}:every"]["tree"]) != lines(T[f"{q}:every"])]
    bad += [f"{k} = {w[k]} is not the score {h!r} with 3 decimals" for k, h in (("H", H[path]), ("H_N", H["N"]), ("H_L", H["L"])) if abs(w[k]-h) > STORED]
    if w["identical"] != (lines(T["N:every"]) == lines(T["L:every"])):
        bad.append("`identical` is wrong")
    if bad:
        raise Wrong(f"{where}: {'; '.join(bad)}")
    return path


def main(runs, *groups):
    """Every stored day end of the archive, synthetic and real feeders, or of these groups."""
    from . import settings
    n = {"N": 0, "L": 0}
    other, near, bad, led = 0, [], [], []
    for g, job, method, rep, psi, case, _, e in settings.days(runs, groups):
        try:
            path = check(e, f"{g} {job} {case}")
            n[path] += 1
            led += [f"{g} {job}"] if path == "L" else []
        except Wrong as x:
            bad.append(str(x))
        if lines(e["trees"]["N:every"]) != lines(e["trees"]["L:every"]):
            other += 1
            near.append((abs(e["runs"]["N:every"]["H"]-e["runs"]["L:every"]["H"]), g, job, case))
    near.sort()
    print(f"{sum(n.values())} day ends: result from new trees {n['N']}, from the Leader {n['L']}; the two searches' trees differ in {other}"
          +(f"; the closest two different trees are {near[0][0]:.4f} H apart ({' '.join(near[0][1:])})" if near else ""))
    print("result from the Leader in: "+(", ".join(led) if led else "none"))
    print("DUAL PASSED" if not bad else f"{len(bad)} WRONG")
    print("\n".join(bad[:20]))
    return bool(bad)


if __name__ == "__main__":
    import sys
    sys.exit(main(*sys.argv[1:]))
