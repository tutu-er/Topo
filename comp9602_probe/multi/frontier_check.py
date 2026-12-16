"""Two independent lower bounds and a counting upper bound for each reading limit."""
from argparse import ArgumentParser
from collections import Counter
from dataclasses import asdict
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from time import perf_counter
import csv
import json

import numpy as np
from scipy.special import ndtr

from .algebra import G, IDLE, menu, require
from .frontier import COST, D, N, TWO, plan, upper_curve
from .records import inputs, read, save
from .schedules import signature_check
from .sweep import FILES

SOURCES = [*FILES, "frontier.py", "frontier_check.py"]


def erasure(orders):
    """Certify the lower bound using only (possibly erased) signal equality.

    This method does not form a Gram matrix and never compares pairs.
    Less than 4/3 total requires equal transfer words. A two-meter
    pulse with unequal label differences costs at least 1 in the
    contrast coordinate. A single such pulse also has a half-integer
    mean opposed to all other (integer) means. With no such pulse,
    deleting one mean at a time tests whether all other pulses can
    share a common value.
    """
    pulses = [a for a in orders if a.price == 36]
    moves = [a for a in orders if a.price == 156]
    require(all(len(a.read) == 2 for a in moves), "Single-meter transfer")
    ids = np.asarray([n for n in range(2**D-1) if n == 0 or n & (n-1)], dtype=np.int32)
    require(len(ids) == 4083, "Family")
    # Independent incidence construction. Multiplication, not path fitting.
    bits = np.asarray(((ids[:, None] >> np.arange(D)) % 2).T, dtype=np.int8)
    x = np.array([bits[a.up]*bits[j] for a in pulses for j in a.read], dtype=np.int8)
    m = np.array([(bits[a.up]-bits[a.down])*bits[j] for a in moves for j in a.read],
                 dtype=np.int8).reshape(-1, len(ids))
    # Erase only the mean of an action. Its within-pulse contrast is
    # still required to agree, even when one of its edges occurs once.
    m = np.vstack((m, np.asarray([bits[a.up]*(bits[a.read[0]]-bits[a.read[1]])
                                 for a in pulses if len(a.read) == 2], dtype=np.int8)
                   .reshape(-1, len(ids))))
    blocks = np.repeat(np.arange(len(pulses)), [len(a.read) for a in pulses])

    def distinct(remove):
        y = x[blocks != remove]
        z = np.vstack((y-y[0], m))
        # Exact ternary signatures use two bits per location.
        words = np.ascontiguousarray(np.packbits(np.vstack((z < 0, z > 0)), axis=0).T)
        return len(np.unique(words.view(f"V{words.shape[1]}").ravel())) == len(ids)

    require(distinct(-1), "A core signature is ambiguous")
    c = sum(1 if len(a.read) == 1 else TWO for a in pulses)
    require(c >= 6, "Not enough pulse weight")
    fragile = Counter(len(a.read) for i, a in enumerate(pulses) if not distinct(i))
    # For uniform integer labels, the smallest nonempty side of any
    # threshold partition has mass >= 1, 4/3 or 2, respectively.
    # If >=2 its minimum variance is >=4/3. The one unequal double
    # pulse gives the last bound, also valid in the first two cases.
    low = (1-1/c if fragile[1] else TWO-TWO**2/c if fragile[2] else TWO-F(4, 9)/c)
    return low, dict(c=str(c), single=fragile[1], double=fragile[2], checks=1+len(pulses))


def check_history(root, raw):
    summary = read(root/"sweep.json")
    require(summary["software"] == inputs(FILES) and len(summary["cases"]) == 4, "Inputs")
    labels = {str(k) for k in range(2**D-1) if k == 0 or k.bit_count() >= 2}
    results, menus = [], {}
    for job in summary["cases"]:
        name = job["case"]
        past = read(raw/"full"/(name+".json.gz"))
        data = read(root/(name+".json.gz"))
        require(all(data[k] == job[k] for k in job) and job["active"] == past["active"]
                and job["cap"] == past["cap"] and set(data["rows"]) == labels
                and all(row["ok"] for row in past["ac"]), "Physical conditions")
        hist = data["rows"]
        for key, item in hist.items():
            v = min(item["slack"])
            require((v >= 0) == (item["status"] == "covered") and
                    (item["margin"] > 0) == (item["status"] != "eliminated") and
                    (int(key).bit_count() > 4 or v > 0), "Missed extremal group")
            if key in past["witnesses"]:
                require(item["slack"] == [p["slack"] for p in past["witnesses"][key]["points"]],
                        "Previously checked endpoint changed")
        require(Counter(t["status"] for t in hist.values()) == job["counts"], "Status counts")
        menus[name] = set(menu(D, job["active"]))
        for size in [0]+list(range(2, D)):
            r = [t for k, t in hist.items() if int(k).bit_count() == size]
            n = Counter(t["status"] for t in r)
            results.append(dict(case=name, size=size, candidates=len(r), covered=n["covered"],
                                missed=n["missed"], eliminated=n["eliminated"],
                                min_margin=min(t["margin"] for t in r),
                                min_endpoint_slack=min(min(t["slack"]) for t in r)))
    return summary["cases"], results, menus


def check(root, raw):
    start = perf_counter()
    before = inputs(SOURCES)
    jobs, histories, menus = check_history(root, raw)
    curve, rec = [], []
    old = F(0)
    for s, (bound, shapes) in enumerate(upper_curve()):
        orders = plan(s)
        ledger = {}
        for job in jobs:
            o = plan(s, job["active"])
            require(set(o) <= menus[job["case"]] and len(o) == N and
                    sum(a.price for a in o) <= COST and sum(len(a.read) for a in o) <= s, "Resources")
            ix = job["active"][:11]
            ix = ix+[next(iter(set(range(D))-set(ix)))]
            require(all((a.up, a.down, a.read) ==
                        (ix[b.up] if b.up >= 0 else -1, ix[b.down] if b.down >= 0 else -1,
                         tuple(sorted(ix[j] for j in b.read)))
                        for a, b in zip(o, orders, strict=True)), "Relabeling")
            ledger[job["case"]] = ix
        total, exam, alt = F(0), None, dict(c="0", single=0, double=0, checks=0)
        if bound.total > 0:
            total, alt = erasure(orders)
            exam = signature_check(D, orders)
            require(exam["distinct"] == 4083 and exam["positive"] == 8333403
                    and F(exam["fraction"])*N == total, "Independent lower bound")
            require(total > old, "Additional reading failed to increase distance")
        else:
            require(s <= 60 and all(a == IDLE for a in orders), "No positive design")
        require(total == bound.total, f"Unclosed bound at {s}: {total}, {bound.total}")
        old = total
        rec.append(dict(upper=bound.record(), slots=s, index_map=ledger, plan=[asdict(a) for a in orders],
                        counts=shapes, exhaustive=exam, erasure=alt))
        types = Counter((a.price, len(a.read)) for a in orders)
        curve.append(dict(slots=s, count_patterns=shapes, reason=bound.reason,
                          cost=sum(a.price for a in orders)/10,
                          pulse1=types[36, 1], pulse2=types[36, 2], transfer2=types[156, 2],
                          idle=types[0, 0], total=str(total), per_trial=str(total/N),
                          D_60=G()*float(total), accuracy_60=float(ndtr(np.sqrt(G()*float(total)/2))),
                          **alt))
        if s >= 61:
            print(s, str(total), exam["minimizer"], bound.reason, flush=True)
    require(inputs(SOURCES) == before, "Sources changed during validation")
    save(root/"curve.json.gz", dict(software=before, rows=rec, curve=curve, histories=histories,
                                    seconds=perf_counter()-start))


def summarize(root, out):
    run = read(root/"curve.json.gz")
    require(run["software"] == inputs(SOURCES), "Curve version")
    out.mkdir(parents=True, exist_ok=True)
    for key in ["curve", "histories"]:
        with (out/(key+".csv")).open("w", newline="", encoding="utf8") as f:
            w = csv.DictWriter(f, fieldnames=run[key][0], lineterminator="\n")
            w.writeheader()
            w.writerows(run[key])


def compare(root, other, log):
    files = ["curve.json.gz", "sweep.json"]+[j["case"]+".json.gz" for j in read(root/"sweep.json")["cases"]]
    checks = {}
    for name in files:
        def normalized(base):
            a = read(base/name)
            a.pop("seconds", None)
            a.pop("workers", None)
            return sha256(json.dumps(a, sort_keys=True, separators=(",", ":")).encode()).hexdigest()
        checks[name] = normalized(root)
        require(checks[name] == normalized(other), "Repeat mismatch "+name)
    save(log, dict(files=len(checks), different=[], scientific_sha256=checks))


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="action", required=True)
    for key, func, params in (("check", check, ["root", "raw"]), ("summarize", summarize, ["root", "out"]),
                              ("compare", compare, ["root", "other", "log"])):
        cmd = sub.add_parser(key)
        cmd.set_defaults(func=func)
        for p in params:
            cmd.add_argument(p, type=Path)
    arg = vars(parser.parse_args())
    del arg["action"]
    arg.pop("func")(**arg)
