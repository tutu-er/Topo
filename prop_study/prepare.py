"""Build screened EDP development inputs from the pinned PROP data reader. No simulation or fitting."""
import argparse
import csv
import hashlib
import importlib.util
import json
from collections import defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
PIN = "fbe496d0fef33a2b5684904307fad48b3c538ddb"
READERS = {
    "edp_feeder": ("cases/edp_feeder.py", "6a60def088f3659e6fc5cbbad55fb908390b0ad3db805665571512d2e58628c7"),
    "mast": ("method/mast.py", "89e01667cb48149db2ba4765927c7dc8151314b3407c727635f100ea9bc6a31e"),
}
# diagnostics/edp_wg.py, development layouts only. Never iterate over all load profiles.
HEADS = dict(F83="45_1", F101="48_4", F100="48_3", F397="39_7", F34="37_1", F95="47_1", F36="37_4")
HISTORY, WINDOW = 120, 480
MIN_KW = 0.05
MIN_R = 0.0005
PROFILES_DIR = Path("data/nonsynthetic_eu_lv_20261123/extracted/Sim_files_190128_OK_V0/RunDss")


def check(ok, why):
    if not ok:
        raise ValueError(why)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def reader(runtime, name):
    rel, expected = READERS[name]
    path = Path(runtime) / "topology_study/ptid" / rel
    check(hashlib.sha256(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest() == expected,
          f"Unexpected {name} implementation; use {PIN}")
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def write_csv(file, rows):
    file.parent.mkdir(parents=True, exist_ok=True)
    with file.open("w", encoding="utf-8-sig", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def write_json(file, data):
    file.parent.mkdir(parents=True, exist_ok=True)
    file.write_text(json.dumps(data, indent=2, ensure_ascii=False, allow_nan=False) + "\n", encoding="utf8")


def eligible(p):
    """Sum hourly demand in kWh with float-roundoff tolerance at exactly 6 kWh."""
    check(p.ndim == 2 and p.shape[1] >= HISTORY, "Incomplete five-day history")
    first = p[:, :HISTORY]
    check(np.isfinite(first).all() and (first >= 0).all(), "Bad history")
    return first.sum(axis=1) >= MIN_KW * HISTORY - 1e-12


def restrict(tree, old_to_new):
    n = len(old_to_new)
    sets = {tuple(sorted(old_to_new[i] for i in group if i in old_to_new)) for group in tree}
    return sorted(x for x in sets if 2 <= len(x) < n)


def reduce_network(edges, pcc, buses):
    """Each physical edge is identified by its child bus. Group series spans by retained descendants.

    Keep the common supply trunk and model single-customer tails separately from shared lines.
    Threshold summed phase R before generating the truth. Preserve excluded impedance for audit.
    """
    n = len(buses)
    check(n > 1, "Too few surviving meters")
    users, depth = defaultdict(list), {}
    raw_z = np.zeros((n, 4))
    for j, bus in enumerate(buses):
        path = []
        while bus != pcc:
            check(bus in edges and bus not in path, f"Bad path at {bus}")
            path.append(bus)
            users[bus].append(j)
            bus, z = edges[bus]
            raw_z[j] += z
        depth.update({b: len(path)-i for i, b in enumerate(path)})
    spans = defaultdict(list)
    for b, members in users.items():
        spans[tuple(members)].append(b)
    result = []
    accounted, model_z = np.zeros_like(raw_z), np.zeros_like(raw_z)
    for members in sorted(spans, key=lambda s: (-len(s), s)):
        route = sorted(spans[members], key=depth.get)
        check(all(edges[b][0] == a for a, b in zip(route, route[1:])), "Non-serial aggregation")
        z = np.sum([edges[b][1] for b in route], axis=0)
        kind = "trunk" if len(members) == n else "single" if len(members) == 1 else "shared"
        keep = kind == "trunk" or z[0] >= MIN_R
        accounted[list(members)] += z
        if keep:
            model_z[list(members)] += z
        result.append(dict(kind=kind, keep=bool(keep), meters=list(members),
                           path=[edges[route[0]][0]] + route, z_ohm=z.tolist()))
    np.testing.assert_allclose(raw_z, accounted, rtol=0, atol=1e-12)
    check(np.all(model_z <= raw_z + 1e-12), "Impedance grew when dropping short segments")
    kept = [e for e in result if e["keep"]]
    for i, e in enumerate(kept):
        e["id"] = i
        e["parent"] = next((p["id"] for p in reversed(kept[:i])
                            if set(e["meters"]) < set(p["meters"])), None)
    check(kept[0]["kind"] == "trunk" and all(e["parent"] is not None for e in kept[1:]), "Disconnected tree")
    return result


def shared(lines):
    return [e for e in lines if e["keep"] and e["kind"] == "shared"]


def truth(lines):
    return sorted(tuple(e["meters"]) for e in shared(lines))


def legacy_truth(module, head, customers):
    """Reconstruct the legacy grouping independently using the pinned RF2 reader and original order."""
    spec = module.spec(head)
    kids = [[i for i, c in enumerate(customers) if c[1] == bus] for bus, _ in spec["kids"]]
    groups = [tuple(s) for s, (bus, _) in zip(kids, spec["kids"]) if len(s) > 1 and bus not in spec["drop"]]
    groups += [tuple(sorted(i for k in inside for i in kids[k])) for inside, *_ in spec["roots"]]
    return sorted(groups)


def network_stats(lines):
    groups = shared(lines)
    branch = sum(any(set(t["meters"]) < set(s["meters"]) for t in groups) for s in groups)
    max_depth = max(sum(i in s["meters"] for s in groups) for i in lines[0]["meters"])
    r = [s["z_ohm"][0]*1000 for s in groups]
    return dict(lines=len(groups), junctions=branch, depth=max_depth,
                min_mohm=round(min(r), 6), max_mohm=round(max(r), 6))


def profile_stats(p):
    energy = p.sum(1)
    nonzero = p[energy > 0]
    return dict(n=len(p), zero5=int((p[:, :HISTORY].max(1) == 0).sum()), zero20=int((energy == 0).sum()),
                constant20=int((np.ptp(p, axis=1) == 0).sum()),
                duplicate_extra20=len(p)-len(np.unique(p, axis=0)),
                duplicate_extra_nonzero20=len(nonzero)-len(np.unique(nonzero, axis=0)),
                mean_kw=round(float(p.mean()), 6), kwh=round(float(energy.sum()), 6),
                daily_median=round(float(np.median(energy/20)), 6),
                peak_median=round(float(np.median(p.max(1))), 6),
                hourly_sd_median=round(float(np.median(p.std(1))), 6))


def feeder(module, name, head, out, ref):
    module.FEEDERS[head] = dict(head=head, pcc=head.split("_")[0])
    customers = module.customers(head)
    a = module.profiles(head)
    check(a.shape == (len(customers), 481), f"Unexpected data dimensions for {name}")
    p = a[:, :WINDOW]
    check(np.isfinite(p).all() and (p >= 0).all(), f"Invalid demand on {name}")
    mask = eligible(p)
    take = np.flatnonzero(mask).tolist()
    order = {old: new for new, old in enumerate(take)}
    edges = module.tree(head)
    pcc = module.FEEDERS[head]["pcc"]
    original = reduce_network(edges, pcc, [x[1] for x in customers])
    reduced = reduce_network(edges, pcc, [customers[i][1] for i in take])
    ref_tree = legacy_truth(module, head, customers)
    check(ref_tree == truth(original), f"{name} initial topology mismatch")
    check(restrict(ref_tree, order) == truth(reduced), f"{name} topology changed beyond series merges")
    mapping, branch_rows = [], []
    for i, (meter, bus, phases, file) in enumerate(customers):
        hist = float(p[i, :HISTORY].sum()/5)
        mapping.append(dict(feeder=name, old_index=i, new_index=order.get(i, ""), meter=meter, bus=bus,
                            phases=".".join(str(j+1) for j in phases), first5_mean_kw=round(hist/24, 9),
                            daily5_kwh=round(hist, 8), total20_kwh=round(float(p[i].sum()), 8),
                            peak20_kw=round(float(p[i].max()), 8), sd20_kw=round(float(p[i].std()), 8),
                            zero20=int(not p[i].any()), status="keep" if i in order else "exclude",
                            adaptive_scale=round(min(1.0, hist/ref), 10) if i in order else "",
                            sha256=digest(module.RUN / "day_20_profile" / file)))
    for label, network in [("before", original), ("after", reduced)]:
        for e in shared(network):
            branch_rows.append(dict(feeder=name, population=label, edge_id=e["id"], parent=e["parent"],
                                    downstream=len(e["meters"]), r_mohm=round(e["z_ohm"][0]*1000, 7),
                                    x_mohm=round(e["z_ohm"][1]*1000, 7)))
    all_n = profile_stats(p)
    retained = profile_stats(p[mask])
    stats = dict(feeder=name, head=head, n_before=len(p), n_removed=len(p)-len(take), n_after=len(take),
                 zero5=all_n["zero5"], zero20=all_n["zero20"], low_nonzero5=len(p)-len(take)-all_n["zero5"],
                 kwh_before=all_n["kwh"], kwh_after=retained["kwh"], kwh_removed=round(float(p[~mask].sum()), 6),
                 kwh_removed_after5=round(float(p[~mask, HISTORY:].sum()), 6),
                 removed_fraction=round(float(p[~mask].sum()/p.sum()), 10))
    for label, idx, net, st in [("before", range(len(p)), original, all_n), ("after", take, reduced, retained)]:
        fields = dict(buses=len({customers[i][1] for i in idx}), three_phase=sum(len(customers[i][2]) == 3 for i in idx),
                      **network_stats(net), **st)
        stats.update({f"{k}_{label}": v for k, v in fields.items() if k not in {"n", "kwh", "zero5", "zero20"}})
    folder = out/name
    folder.mkdir(parents=True, exist_ok=True)
    write_json(folder/"network.json", dict(feeder=name, head=head, pcc=pcc, n_before=len(p), n_after=len(take),
               z_order=["R_phase","X_phase","R_neutral","X_neutral"], unit="ohm", service_included=False,
               original_truth=ref_tree, screened_truth=truth(reduced), old_indices=take,
               ids=[customers[i][0] for i in take], edge_audit=reduced))
    np.savetxt(folder/"p_kw.csv", p[mask].T, delimiter=",", comments="", fmt="%.17g",
               header=",".join(customers[i][0] for i in take))
    np.testing.assert_array_equal(np.loadtxt(folder/"p_kw.csv", delimiter=",", skiprows=1), p[mask].T)
    return stats, mapping, branch_rows


def build(runtime, raw, out, public):
    module = reader(runtime, "edp_feeder")
    module.RUN = raw / PROFILES_DIR
    module.DROP_BELOW = MIN_R
    pool = raw / "outputs/topology_study/edp_profiles.npz"
    with np.load(pool, allow_pickle=False) as bank:
        dev = bank["p_kw"][bank["pool"] == "dev", :HISTORY]
    ref = float(np.median(np.minimum(3*dev, 14.5).sum(1)/5))
    check(len(dev) == 996 and abs(ref-13.7655) < 1e-8, "Reference pool changed; check provenance")
    rows, customers, branches, audits = [], [], [], []
    for key, head in HEADS.items():
        row, ids, edges = feeder(module, key, head, out, ref)
        rows.append(row)
        customers.extend(ids)
        branches.extend(edges)
        audits.append(audit(key, ids))
    check(len({c["meter"] for c in customers}) == len(customers), "Duplicate source customer")
    check(sum(s["n_after"] for s in rows)==348 and sum(s["lines_after"] for s in rows)==33,
          "Different population or reduction than the screening audit")
    write_csv(out/"customer_map.csv", customers)
    inputs = ("feeder", "new_index", "meter", "bus", "phases", "daily5_kwh", "adaptive_scale")
    write_csv(out/"retained_history.csv", [{k: c[k] for k in inputs} for c in customers if c["status"] == "keep"])
    write_csv(public/"summary.csv", rows)
    write_csv(public/"shared_lines.csv", branches)
    write_csv(public/"screen_audit.csv", audits + [audit("ALL", customers)])
    write_json(public/"inputs.json", dict(code=PIN, input="EDP 10.17632/685vgp64sm.1", load_scale=1,
               window_hours=WINDOW, reference_hours=HISTORY, min_mean_kw=MIN_KW, min_r_ohm=MIN_R,
               n_dev=len(dev), ref_kwh=round(ref, 8), dev120_float64_le_sha256=hashlib.sha256(dev.astype("<f8").tobytes()).hexdigest(),
               edp_tables={f:digest(module.RUN/f) for f in ["Load_indexed.txt","Loadshape.txt","linecode.txt",
                        "Line_indexed_check.txt","Transformer_ind.txt","fuse_indexed.txt"]},
               profile_manifest_sha256=hashlib.sha256("".join(c["sha256"] for c in customers).encode()).hexdigest()))
    print("7 feeders:", {k: round(sum(s[k] for s in rows), 6) for k in
          ("n_before", "n_after", "lines_before", "lines_after","kwh_before","kwh_after","kwh_removed","kwh_removed_after5")})


def audit(key, ids):
    """The 20-day fields describe screening drift only. Never use them for eligibility or DERs."""
    enough = lambda c: float(c["total20_kwh"]) >= WINDOW * MIN_KW
    active = [c for c in ids if c["status"] == "keep"]
    removed = [c for c in ids if c["status"] == "exclude"]
    returned = [c for c in removed if c["daily5_kwh"] == 0 and c["zero20"] == 0]
    scale = [c["adaptive_scale"] for c in active]
    return dict(feeder=key, n=len(ids), retained=len(active), removed=len(removed),
                zero_entire_record=sum(c["zero20"] for c in removed),
                zero5_then_active=len(returned),
                zero5_then_active_kwh=round(sum(c["total20_kwh"] for c in returned), 6),
                removed_but_mean20_ge_50w=sum(enough(c) for c in removed),
                retained_but_mean20_lt_50w=sum(not enough(c) for c in active),
                retained_median_daily5_kwh=round(float(np.median([c["daily5_kwh"] for c in active])), 6),
                scale_p25=round(float(np.percentile(scale, 25)), 6),
                scale_median=round(float(np.median(scale)), 6),
                scale_p75=round(float(np.percentile(scale, 75)), 6),
                scale_capped_at_one=sum(x == 1 for x in scale))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw", type=Path, required=True, help="Data root with data/ and outputs/")
    parser.add_argument("--runtime", type=Path, help="Code root containing topology_study/ (defaults to --raw)")
    parser.add_argument("--out", type=Path, default=ROOT/"local/screened_inputs")
    parser.add_argument("--public", type=Path, default=ROOT/"screened")
    args = parser.parse_args()
    build(args.runtime or args.raw, args.raw, args.out, args.public)
