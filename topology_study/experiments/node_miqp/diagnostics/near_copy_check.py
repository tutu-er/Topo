"""The branch audit's open lines that a near copy stands in for (2026-12-07, a supplement to branch_audit.py). The
audit judges a missing true line L with no false line in its way by adding it (X + L). When X holds a false line W
nested with L that differs from it by at most 2 homes (a home on the wrong side of a cable), the move that can fix
it is the swap: W out, L in. This check applies it, then the same end steps (prune, the decided step), and reports
g = H(X) - H(after them) and whether L is kept. Only the trees whose audit rows (OUT of branch_audit.py) hold such a
line are rebuilt.
Run from topology_study (PYTHONPATH set):
    python -B experiments/node_miqp/diagnostics/near_copy_check.py AUDIT OUT ROWS [ROWS ...]
"""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

OPEN = ("no gain", "below m", "stopped by the price", "missed, < m")


def main():
    from ptid.method.identify import place_load
    from ptid.method.sets import canonical, lines_of
    from ptid.runs import main_cases as mc
    from ptid.runs.node_probe2 import decided
    from ptid.runs.node_study import score
    from branch_audit import M, on_meters, trees_of
    from wrong_cert_check import model_for, name_of
    audit, out, paths = sys.argv[1], sys.argv[2], sys.argv[3:]
    want = {}
    for x in open(audit):
        a = json.loads(x)
        if any(e["cls"] in OPEN and not e["blocked"] and e["node_true"] for e in a["missing"]):
            want[(a["file"], a["feeder"], a["tree"])] = a
    print(f"{len(want)} trees with open lines to check", flush=True)
    for path in paths:
        for x in open(path):
            r = json.loads(x)
            for label, f, data, Xg, rec in trees_of(path, r):
                key = (Path(path).name, name_of(r), label)
                if key not in want:
                    continue
                n = f.n
                model = model_for(data, Xg, n, rec.get("load") is not None if "arms" not in r else
                                  r.get("load_modelled"))
                leaves = model.leaves

                def placed(groupings):
                    M_ = canonical(on_meters(groupings, n))
                    return lines_of(place_load(model, M_)[0] if leaves > n else M_, leaves)

                def ends(groupings):
                    T, pr = mc.prune(model, placed(groupings))
                    T, dc = decided(model, T)
                    return on_meters(T, n), score(model, T)

                Tm = on_meters(canonical(f.truth()[0]), n)
                X = sorted(on_meters(Xg, n), key=len)
                hX = score(model, placed(X))
                moves = []
                for L in sorted(Tm-set(X), key=len, reverse=True):
                    for W in set(X)-Tm:
                        a, b = set(L), set(W)
                        if (a < b or b < a) and len(a ^ b) <= 2:
                            Ym, hY = ends([C for C in X if C != W]+[L])
                            g = hX-hY
                            moves.append(dict(line=len(L), out=len(W), gain=round(g, 2), kept=L in Ym,
                                              cls=("pays" if g >= M else "pays, < m" if g > 0 else "does not pay")
                                              if L in Ym else "L dropped by the end steps"))
                with open(out, "a") as fo:
                    fo.write(json.dumps(dict(file=key[0], feeder=key[1], tree=label, n=n, moves=moves))+"\n")
                print(key, moves, flush=True)


if __name__ == "__main__":
    main()
