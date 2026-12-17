"""Separate the fixed-tree history checks from the nonlinear replay."""
from dataclasses import replace
from time import perf_counter

import numpy as np

from multi.algebra import members, require
from multi.feeders import FLOOR, UNIT, lead_group, devices, envelopes
from probe.model import (K, BASE, EFF, PS, CFG, build, fit_tree, vector,
                         coefficients, boxfit)
from probe.replay import physical, truth_audit
from .model import SIGNAL, SIGMA


def setup(inputs):
    """The proposal chooses anchors, but is not a certificate that they are valid."""
    lead, flex = lead_group(inputs), devices(inputs)
    d = len(inputs.laterals)
    a = min(i for i in flex if lead >> i & 1)
    ref = min(i for i in flex if not lead >> i & 1)
    targets = [i for i in range(d) if i not in (a, ref)]
    readers = [inputs.laterals[i][0] for i in targets+[ref]]
    pulse = K/BASE*vector(len(inputs.room_up), [flex[a]])
    h = build(inputs, FLOOR)
    require(h.model.Pt.shape[0] == CFG["history_hours"] == 192, "Unexpected history")
    np.testing.assert_allclose([K, BASE, EFF*FLOOR, K/BASE*UNIT, 2*1.02**2*PS.sigma_v],
                               [3, 200, .01, SIGNAL, SIGMA], rtol=1.e-13, atol=0)
    menu = np.stack([np.zeros_like(pulse), pulse])
    band = envelopes(h, [(-1, -1), (a, -1)], menu)
    require(float(band["controls"][1]["cost"]) == 3.6, "Unexpected action price")
    info = dict(homes=len(pulse), proposal=members(lead, d), pulse_lateral=a,
                pulse_meter=flex[a], reference=ref, targets=targets, readers=readers,
                linear=band, bill=CFG["trials"]*3.6, trials=CFG["trials"])
    return h, menu, info


def masks(h, info, inside=False):
    """Flat plus the positive words, or flat plus the negative words."""
    groups = h.inputs.laterals
    targets = info["targets"]
    bits = (np.arange(2**len(targets))[:, None] >> np.arange(len(targets))) & 1
    u = bits@np.stack([vector(h.model.n, groups[i]) for i in targets])
    if inside:
        u[1:] = 1.-u[1:]   # A, C and targets whose signed coordinate is zero
        bits *= -1
    else:
        u[1:] += vector(h.model.n, groups[info["pulse_lateral"]])
    return bits, u


def witnesses(h, info, pulse, existing=None, inside=False):
    """Project once, then refit the nuisance coefficients for each mask.

    The QR factorization concerns only the flat branches. A fixed new
    column changes the right-hand side. Verify the *uncompressed* score
    of every stored vector. Do not discard the orthogonal residual.
    """
    t0 = perf_counter()
    cap, domains = h.gate("broad")
    require(domains is not None, "Flat and proposal must pass the same gate")
    m, flat = h.model, h.trees[0]
    bits, u = masks(h, info, inside)
    z, k = flat.Z, len(flat.family)
    W = z-m.gamma*z.mean(axis=1, keepdims=True)
    sd = np.sqrt(m.sigma2)
    A = np.hstack([((b@z.T)[:, None, :]*W.T).reshape(-1, k) for b in (m.Pt, m.Qt)])/sd
    delta = (UNIT/sd)*(m.Pt@u.T).T[:, :, None]*(u-m.gamma*u.mean(1, keepdims=True))[:, None, :]
    Y = (m.Yt/sd).ravel()-delta.reshape(len(bits), -1)
    surcharge = np.full(len(bits), flat.penalty+h.beta)
    surcharge[0] = flat.penalty
    frozen = .5*np.sum((Y-A@flat.fit)**2, axis=1)+surcharge
    if existing is None:
        Q, T = np.linalg.qr(A)
        rhs = Y@Q
        parameters = np.empty((len(bits), A.shape[1]))
        parameters[0] = flat.fit
        for j in range(1, len(bits)):
            parameters[j], _ = boxfit(T, rhs[j], flat.lo, flat.hi)
    else:
        parameters = np.asarray(existing)
    require(parameters.shape == (len(bits), 2*k) and np.all(parameters >= flat.lo)
            and np.all(parameters <= flat.hi), "History witness outside its box")
    scores = .5*np.sum((parameters@A.T-Y)**2, axis=1)+surcharge
    require(np.all(scores < cap-1.e-6), "Missing a history-compatible floor witness")
    require(CFG["r_min_mohm"] == FLOOR <= CFG["segment_r_max_mohm"]
            and CFG["segment_x_max_mohm"] >= 0, "Added-line range")
    # Physical signs: source minus terminal drops at i minus those at C.
    drop = parameters@coefficients(z, pulse, np.zeros_like(pulse)).T
    drop += (UNIT*(u@pulse))[:, None]*u
    observed = drop[:, info["readers"]]
    contrast = observed[:, :-1]-observed[:, -1:]
    err = float(np.max(abs(contrast-SIGNAL*bits)))
    require(err < 2.e-16, "Failed to eliminate the common trunk")
    independent = []
    for j in sorted({1, len(bits)-1, int(scores.argmax()), int(frozen.argmax())}-{0}):
        group = tuple(int(i) for i in np.flatnonzero(u[j]))
        tree = fit_tree(m, h.inputs.laterals, group, floor=FLOOR)
        point = parameters[j].reshape(2, -1)
        full = np.array([point[:, flat.family.index(v)] if v != group else [UNIT, 0.]
                         for v in tree.family]).T.flatten()
        require(np.all(tree.lo <= full) and np.all(full <= tree.hi), "Explicit box")
        error = abs(tree.score(full)-scores[j])
        require(error < 1.e-7, "Inconsistent group score")
        independent.append(dict(index=j, score=tree.score(full), error=error))
    summary = dict(hours=len(m.Pt), n=len(bits), inside=inside, cap=cap, beta=h.beta,
                   allowance=h.allowance("broad"), flat=scores[0], proposal=h.trees[1].score(h.trees[1].fit),
                   max_score=max(scores), min_slack=cap-max(scores), frozen_max=max(frozen),
                   frozen_misses=int(sum(frozen > cap)), floor_misses=int(sum(scores > cap)),
                   qr_checks=independent, contrast_error=err)
    return dict(summary=summary, parameters=parameters, frozen=frozen, scores=scores,
                seconds=perf_counter()-t0)


def schedule(plan, count):
    """Cycle over pulses, with disjoint time slots for all paired records."""
    x = np.array(plan[:-1], dtype=int)
    start = np.r_[0, x.cumsum()]
    per = np.diff((start[:, None]+np.arange(count))//count, axis=0)
    require(np.array_equal(per.sum(1), x) and np.ptp(per.sum(0)) <= 1, "Schedule mismatch")
    return per


def validation(case, h, menu, info, record, cap):
    """Simulated labels enter only here, after the plan has been selected."""
    sim = case.simulator
    actual = tuple(sim.f.shared)
    ok = not actual or (info["pulse_lateral"] in actual and info["reference"] not in actual)
    require(ok, "Replay violates the anchor condition")
    if actual:
        group = tuple(sorted(i for j in actual for i in h.inputs.laterals[j]))
        inputs = replace(case.inputs, group=group)
        check = truth_audit(replace(case, inputs=inputs), build(inputs, FLOOR), cap)
    else:
        check = truth_audit(case, h, cap)
    ac = physical(case, h, menu)
    require(all(row["ok"] for row in ac.checks), "AC operating point")
    # Fixed before observing any voltages: first minimum-sized target.
    plan, L = record["whole"]["plan"], record["loss"]
    rows = schedule(plan, CFG["trials"])
    hit = int(np.argmin(plan[:-1]))
    t = np.array(plan[:-1])
    t[hit] -= L-plan[-1]
    require(min(t) > 0, "Missing observation stream")
    n = len(t)
    reads = np.stack((info["readers"][:-1], [info["readers"][-1]]*n))
    meters = sim.meters.base
    gain = meters.v_gain[reads]
    levels = ac.voltages[:, reads+1]
    # Exact average of squared Gaussian-perturbed AC magnitudes. The two
    # windows, every target and every *use* of the reference are disjoint.
    size = (CFG["repeats"], 2, 2, n)
    seed = [20261217, sim.f.seed, sim.f.n, round(1e3*sim.f.r_shared)]
    rng = np.random.default_rng(seed)
    amp = 1+gain+meters.v_noise*rng.standard_normal(size)/np.sqrt(t)
    sq = levels**2*(amp**2+(meters.v_noise**2/t)*rng.chisquare(t-1, size=size))
    obs = (sq[:, 1, 1]-sq[:, 1, 0])-(sq[:, 0, 1]-sq[:, 0, 0])
    truth = np.array([i in actual for i in info["targets"]])
    mistakes = (obs > SIGNAL/2) != truth
    wrong = int(mistakes.any(1).sum())
    return dict(actual=actual, anchor_ok=ok, truth=check, ac=ac.checks, attack=info["targets"][hit],
                retained=t, seed=seed, mean=obs.mean(0), sd=obs.std(0, ddof=1),
                wrong_by_target=mistakes.sum(0), correct=len(obs)-wrong, wrong=wrong,
                undecided=0, total=len(obs), schedule=rows)
