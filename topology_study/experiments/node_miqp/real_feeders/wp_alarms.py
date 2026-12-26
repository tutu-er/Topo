"""How often a price lets in a line that is not there (REPORT_WP.md, section 4): wp_alarms.py FOLDER   (the outputs of `wp_test.py replay` and `go`)

Runs whose PROP tree is exactly the true tree have no line left to find. Every line a lower price adds there is a false alarm. NOISE allows 5% a node, NOISE99 1%;
below about 10 branches the line price alone keeps the rate under 5%, so the expected number counts the nodes of 10 or more."""
import contextlib
import io
import sys

with contextlib.redirect_stdout(io.StringIO()):
    import wp_table as T


def widths(tree, n):
    """The number of branches of every node of the tree (root: all meters)."""
    S = [frozenset(range(n)), *(frozenset(c) for c in tree)]
    out = []
    for s in S:
        kids = [c for c in S if c < s and not any(c < d < s for d in S)]
        out.append(len(kids)+len(s-frozenset().union(*kids)))
    return out


print("| runs with the exact tree under PROP | runs | nodes of 10 branches or more | expected false alarms at 5% / 1% of them | runs with a new false line: NOISE | NOISE99 | NONE |\n|---|---:|---:|---|---:|---:|---:|")
for name, Q in (("real feeders", list(T.rf.values())), ("synthetic, 8 days", list(T.syn[8].values())), ("synthetic, 6 days", list(T.syn[6].values()))):
    R = [q for q in Q if not q["prop"]["false"] and q["prop"]["found"] == q["prop"]["true"]]
    W = [w for q in R for w in widths(q["rules"]["NOW"]["tree"], q["n"]) if w >= 10]
    bad = {r: ([1 if T.final(q, r)["false"] else 0 for q in R] if all(T.final(q, r) for q in R) else None) for r in T.RULES[1:]}
    print(f"| {name} | {len(R)} of {len(Q)} | {len(W)} | {.05*len(W):.1f} / {.01*len(W):.1f} | "+" | ".join(str(sum(bad[r])) if bad[r] is not None else "-" for r in T.RULES[1:])+" |")
