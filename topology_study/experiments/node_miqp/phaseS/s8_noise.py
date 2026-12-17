"""S8 add-on: the size of run-to-run noise, from D1's days that equal D0 by construction (no leader switch in either
arm), against D1's and D3's differences from D0 on all days. Runs s8_report.py's code with the same arguments."""
import io, sys, contextlib
src = open(sys.argv[1], encoding="utf-8").read()
sys.argv = [sys.argv[1]] + sys.argv[2:]
g = {"__name__": "s8"}
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(src, sys.argv[0], "exec"), g)
MS, ref = g["MS"], g["MS"]["D0"]
def diff(lab, days):
    d = dict(n=0, kept=0, kw=0, kl=0, cert=0, certl=0, cab=0, rb=0, tree=0)
    for c in days:
        a, r = MS[lab][c], ref[c]
        d["n"] += 1
        d["kept"] += a["kept"] - r["kept"]; d["kw"] += a["kept"] > r["kept"]; d["kl"] += a["kept"] < r["kept"]
        if a["cert"] is not None and r["cert"] is not None:
            d["cert"] += a["cert"] - r["cert"]; d["certl"] += a["cert"] < r["cert"]
        d["cab"] += a["found"] - r["found"]; d["rb"] += a["rb"] - r["rb"]; d["tree"] += a["tree"] != r["tree"]
    return d
for lab in ("D1", "D3"):
    common = [c for c in MS[lab] if c in ref]
    nosw = [c for c in common if MS["D1"].get(c, {}).get("switches") == 0 and ref[c]["switches"] == 0]
    sw = [c for c in common if c not in nosw]
    for nm, days in (("no switch in D0 or D1 (D1 = D0 by construction)", nosw), ("the other days", sw), ("all", common)):
        d = diff(lab, days)
        print(f"{lab} vs D0, {nm}: days {d['n']}, tree differs {d['tree']}, kept meters {d['kept']:+d} (better {d['kw']} / worse {d['kl']}), "
              f"certified lines {d['cert']:+d} (days with fewer {d['certl']}), cabinet lines found {d['cab']:+d}, behind-cabinet right paths {d['rb']:+d}")
