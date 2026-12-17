"""P2 study, preliminary verification (PROTOCOL.md section 3): eta_s on the 96 development cases (passive 5 days) and
the three arms' line prices beta (H units) at 5 + 0 (N = 120 n) and at the 5 + 1 day end (N = 144 n; eta_s from the
120 passive hours). Reads eta_dev96.jsonl (one row per case: name, n, eta_meter, eta_leaves), writes PRELIMINARY.md."""
import json
import math
import sys
from pathlib import Path

here = Path(__file__).parent
rows = [json.loads(x) for x in open(here/"eta_dev96.jsonl") if x.strip()]
assert len(rows) == 96 and len({r["name"] for r in rows}) == 96
M_MARGIN = math.log(100)


def prices(n, eta, T):
    N = T*n
    p2 = .5*math.log(N*(1+(N-1)*eta))
    return dict(N=N, orig=math.log(N)-1.96, bic=math.log(N), p2=p2, peff=2*p2/math.log(N),
                lam_eff=math.log(N)-p2, lam_asym=-.5*math.log(eta))


def q(xs, p):
    xs = sorted(xs)
    k = (len(xs)-1)*p
    lo, hi = math.floor(k), math.ceil(k)
    return xs[lo]+(xs[hi]-xs[lo])*(k-lo)


def dist(xs):
    return f"{min(xs):.4f} / {q(xs, .25):.4f} / {q(xs, .5):.4f} / {q(xs, .75):.4f} / {max(xs):.4f}"


sets = {"A": [r for r in rows if r["name"].split("_")[3][0] in "AN"],
        "M": [r for r in rows if r["name"].split("_")[3][0] == "M"], "all": rows}
out = ["# P2 study: preliminary verification (96 development cases, before any identification row)", "",
       "eta_s from G_s = sum_i X_i'X_i, X_i = meter i's time-centred (P_i, Q_i), 120 passive hours (`eta_dev96.jsonl`, "
       "`eta_check.py` on code 6a7e139). Line prices beta in H units per line. Max |eta(meters) - eta(model leaves)| = "
       f"{max(abs(r['eta_meter']-r['eta_leaves']) for r in rows):.1e}; the unmetered-load leaf is modelled in "
       f"{sum(r['load'] for r in rows)} of 96 cases at 5 days.", ""]
for T, label in ((144, "5 + 1 day end (N = 144 n)"), (120, "5 + 0 (N = 120 n)")):
    out += [f"## {label}", "", "| set | cases | mean eta_s | mean p_eff | mean ORIG | mean BIC | mean P2 | mean P2 - ORIG | "
            "P2 < ORIG | min P2 | P2 < m = 4.605 | mean lambda_eff (exact / -1/2 ln eta) |",
            "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|"]
    for s, R in sets.items():
        P = [prices(r["n"], r["eta_meter"], T) for r in R]
        mean = lambda k: sum(p[k] for p in P)/len(P)
        out.append(f"| {s} | {len(R)} | {sum(r['eta_meter'] for r in R)/len(R):.4f} | {mean('peff'):.3f} | "
                   f"{mean('orig'):.3f} | {mean('bic'):.3f} | {mean('p2'):.3f} | {mean('p2')-mean('orig'):+.3f} | "
                   f"{sum(p['p2'] < p['orig'] for p in P)} | {min(p['p2'] for p in P):.3f} | "
                   f"{sum(p['p2'] < M_MARGIN for p in P)} | {mean('lam_eff'):.3f} / {mean('lam_asym'):.3f} |")
    out.append("")
out += ["## Distributions at the 5 + 1 day end (min / Q1 / median / Q3 / max)", "",
        "| set | eta_s | p_eff | ORIG | P2 | P2 - ORIG |", "|---|---|---|---|---|---|"]
for s, R in sets.items():
    P = [prices(r["n"], r["eta_meter"], 144) for r in R]
    out.append(f"| {s} | {dist([r['eta_meter'] for r in R])} | {dist([p['peff'] for p in P])} | "
               f"{dist([p['orig'] for p in P])} | {dist([p['p2'] for p in P])} | {dist([p['p2']-p['orig'] for p in P])} |")
out += ["", "## Per layout at the 5 + 1 day end (mean over 12 cases: seeds 81-86 x 2 draws)", "",
        "| layout | n | mean eta_s | min / max eta_s | mean P2 | ORIG | P2 - ORIG |", "|---|---:|---:|---|---:|---:|---:|"]
for lay in ("A1", "A2s2", "A2p", "N0", "M1", "M2s", "M2p", "M0"):
    R = [r for r in rows if r["name"].split("_")[3] == lay]
    P = [prices(r["n"], r["eta_meter"], 144) for r in R]
    e = [r["eta_meter"] for r in R]
    out.append(f"| {lay} | {R[0]['n']} | {sum(e)/len(e):.4f} | {min(e):.4f} / {max(e):.4f} | "
               f"{sum(p['p2'] for p in P)/len(P):.3f} | {P[0]['orig']:.3f} | "
               f"{sum(p['p2']-p['orig'] for p in P)/len(P):+.3f} |")
out += ["", "## Per case (5 + 1 day end)", "", "| case | n | eta_s | p_eff | ORIG | BIC | P2 |", "|---|---:|---:|---:|---:|---:|---:|"]
for r in sorted(rows, key=lambda r: r["name"]):
    p = prices(r["n"], r["eta_meter"], 144)
    out.append(f"| {r['name'].replace('main_edp_dev_', '')} | {r['n']} | {r['eta_meter']:.4f} | {p['peff']:.3f} | "
               f"{p['orig']:.3f} | {p['bic']:.3f} | {p['p2']:.3f} |")
(here/"PRELIMINARY.md").write_text("\n".join(out)+"\n", encoding="utf-8")
print("\n".join(out[:30]))
