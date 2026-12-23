"""The world of a probing day: python same_world.py DAY.jsonl OUT.json [--ref ROWS.jsonl]
P1.3's checker (noise_gate.replay, unchanged) replays the logged day: every reading, gain, noise draw, demand, source voltage,
PV, battery state and settled payment as logged. OUT holds the digest of what no order can change; --ref: another day of the same
case (PROP's stored day) must have the same digest and the same start tree. Prints SAME WORLD, or fails."""
import argparse
import json

import noise_gate as G


def one(path, case=None):
    r, = [x for x in map(json.loads, open(path, encoding="utf-8")) if case in (None, x["feeder"])]
    fields, *_ = G.replay(r)
    return r["feeder"], fields, sorted(tuple(sorted(C)) for C in r["splits"]["1"]["start"]["tree"])


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("day")
    p.add_argument("out")
    p.add_argument("--ref")
    a = p.parse_args()
    case, F, tree = one(a.day)
    if a.ref:
        _, W, start = one(a.ref, case)
        assert F.keys() == W.keys(), sorted(F.keys() ^ W.keys())
        for k in F:
            G.equal(k, F[k], W[k])
        assert tree == start, "another start tree"
    json.dump(dict(case=case, fields=len(F), sha256=G.digest(F), ref=a.ref), open(a.out, "w", encoding="utf-8"))
    print(f"SAME WORLD {case}: {len(F)} fields {G.digest(F)[:12]}"+(" equal to the reference day" if a.ref else ""))


if __name__ == "__main__":
    main()
