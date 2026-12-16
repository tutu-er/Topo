"""Stage 1. Fit each tree, compare to Topo and validate a three-terminal check."""
import argparse
import json
from pathlib import Path
from time import perf_counter

import numpy as np

from .model import (CFG, EFF, PS, ZBASE, build, make_case, pricing, roles, to_json)
from .screen import screen, structural_test


def history_check(case, h, legacy=False):
    old = [t.check["old_box_score"] for t in h.trees]
    row = dict(name=case.name, floor_mohm=h.floor, roles=roles(case.inputs),
               n=h.model.n, hours=h.model.T, gamma=h.model.gamma, sigma2=h.model.sigma2,
               beta=h.beta, ps=h.model.p_s, old_gain=old[0]-old[1], archived_gain=case.legacy_gain,
               design_scores=[t.score(t.fit) for t in h.trees],
               fit_gaps=[t.fit_gap for t in h.trees], fits=[t.check.copy() for t in h.trees])
    if case.legacy_gain is not None and abs(row["old_gain"] - case.legacy_gain) > 1e-4:
        raise AssertionError("Old-box gain disagrees with archived N6")
    for tree, check in zip(h.trees, row["fits"]):
        if legacy:
            hist = h.inputs.history
            fc = pricing.forecast(hist, hist["P"], hist["Q"], h.inputs.hour)
            pred = pricing.prediction(h.model, tree.family, fc)
            from ptid.method.model import Fitter
            x = Fitter(h.model, tree.family).rss(tree.family)[1]
            rec = np.column_stack([tree.response(u) @ x for u in np.eye(h.model.n)])
            check["dy_error"] = np.max(abs(pred["dy"] - rec))
            if check["dy_error"] > 1e-8:
                raise AssertionError("Prediction unit check failed")
    for mode in ("tight", "broad"):
        cap, domains = h.gate(mode)
        row[mode] = dict(cap=cap, m=h.allowance(mode), compatible=domains is not None)
    return row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--legacy", action="store_true", help="also run Topo's Gurobi fitter")
    args = parser.parse_args()
    started = perf_counter()
    rows = []
    for name, seed, levels in (("small", 21, (0, 6)), ("n6", 61, (0, 4))):
        for level in levels:
            case = make_case(name, seed, level)
            for floor in ([4, 0] if name == "small" else [4]):
                h = build(case.inputs, floor, legacy=args.legacy)
                row = history_check(case, h, args.legacy)
                cap, domains = h.gate("broad")
                if domains is None:
                    raise AssertionError("First pair unavailable")
                menu, records = screen(h, domains)
                if menu is None:
                    raise AssertionError("Missing baseline or participants")
                row["screen"] = records
                row["structure"] = structural_test(h, domains, menu, CFG["readings"],
                                                   CFG["comparison_budget"])
                rows.append(row)
                print(row["name"], floor, row["design_scores"], len(menu), row["structure"].get("max_common_q"))
    results = dict(zbase_ohm=ZBASE, effective_per_mohm=EFF, band=PS.band, rows=rows,
                   wall_seconds=perf_counter()-started)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(results, default=to_json, allow_nan=False, indent=2), encoding="utf8")


if __name__ == "__main__":
    main()
