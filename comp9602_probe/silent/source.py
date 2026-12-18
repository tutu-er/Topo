"""Regenerate the two small QR archives inside the pinned Topo checkout.

This is the only module needing the parent project. The portable experiment
reads the exported matrices and rechecks its witnesses without that checkout.
"""

import argparse
import json
from pathlib import Path

import numpy as np

from cutprobe.feeder import HIST_SEED, UNIT, history
from prepare import REV, check_vendor
from probe.model import BASE, EFF, K, ZBASE, to_json


def export(players, mask, folder):
    (_, h, trees, members, group, _, _), info = history(players)
    a, b = trees[0], trees[mask]
    laterals = h.inputs.laterals
    inside = members(mask)
    order = inside + tuple(i for i in range(len(laterals)) if i not in inside)
    meters = [laterals[i][0] for i in order]
    controls = meters[: len(inside)]
    # Verify the actual terminal response matrices, including all references.
    direction = np.r_[np.ones(len(inside)), np.zeros(len(order) - len(inside))]
    entries = []
    for label, tree in enumerate((a, b)):
        root = tree.family.index(tuple(range(h.model.n)))
        line = None if label == 0 else tree.family.index(group(mask))
        local = [
            [tree.family.index(laterals[i]), tree.family.index((laterals[i][0],))]
            for i in order
        ]
        for j, meter in enumerate(meters):
            response = tree.response(np.eye(h.model.n)[meter])[meters]
            expected = np.zeros_like(response)
            expected[:, root] = 1
            expected[j, local[j]] = 1
            if label:
                expected[:, line] = direction * direction[j]
            np.testing.assert_array_equal(response, expected)
        # Check the full residual before storing its smaller, QR-reduced form.
        r, x = tree.fit.reshape(2, -1)
        raw = ((h.model.Pt @ tree.Z.T) * r + (h.model.Qt @ tree.Z.T) * x) @ tree.Z
        resid = raw - h.model.gamma * raw.mean(axis=1, keepdims=True) - h.model.Yt
        raw_score = 0.5 * np.sum(resid**2) / h.model.sigma2 + tree.penalty
        np.testing.assert_allclose(raw_score, tree.score(tree.fit), rtol=1e-11)
        entries.append(
            dict(
                family=tree.family,
                root=root,
                disputed=line,
                local=local,
                lo=tree.lo,
                hi=tree.hi,
                penalty=tree.penalty,
                constant=tree.constant,
                A=tree.A,
                c=tree.c,
                fit=tree.fit,
                raw_score=raw_score,
                fit_gap=tree.fit_gap,
            )
        )
    best = min(t.score(t.fit) for t in trees)
    np.testing.assert_allclose(best, a.score(a.fit), atol=1e-10)
    out = dict(
        revision=REV,
        source=info["source"],
        seed=HIST_SEED,
        hours=info["historical_hours"],
        homes=h.model.n,
        mask=mask,
        laterals=laterals,
        inside=inside,
        meters=meters,
        controls=controls,
        unit_mohm=UNIT,
        unit_coeff=UNIT * EFF,
        z_base_ohm=ZBASE,
        base_kw=BASE,
        step_kw=K,
        beta=info["beta"],
        allowance=info["allowance"],
        cap=info["cap"],
        trees=entries,
    )
    path = folder / f"homes{h.model.n}.json"
    data = json.dumps(out, default=to_json, ensure_ascii=True, allow_nan=False)
    # Keep the QR rows on separate lines without thousands of one-number rows.
    path.write_text(
        data.replace("], [", "],\n [").replace('", "', '",\n "') + "\n",
        encoding="utf8",
        newline="\n",
    )
    print(
        path.name, "mask", mask, "meters", meters, "historical score cap", info["cap"]
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    args = p.parse_args()
    check_vendor()
    args.folder.mkdir(parents=True, exist_ok=True)
    for size, subset in ((2, 1), (4, 7)):
        export(size, subset, args.folder)
