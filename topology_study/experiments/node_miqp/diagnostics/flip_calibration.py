"""CF4 (phaseH/search_analysis.md, idea I3's cheap form; development seeds only): is a gap in H a calibrated log-odds?
Source: the probing days' hourly records (probe_cert with AIM_LOG). At every build (hour 0 and each rebuild) each
question k carries `toward` = [MAST distance of the questions' tree T minus k's, right paths of k minus T's]; every
hour carries the gap H(k) - H(T) of the open and the closed questions. A question with a MAST change is "right" when
it is closer to the truth (toward > 0). Read literally, H says P(k right) = 1 / (1 + exp(gap)); a temperature tau
reads it as 1 / (1 + exp(gap / tau)). Reported: the share right per gap bin, at the day's last hour (one value per
question and day) and over all hours, and the tau that fits best (maximum likelihood on a grid).
usage: python -B flip_calibration.py ROWS..."""
import json
import math
import sys

BINS = [(-1e9, -9.2), (-9.2, -4.6), (-4.6, -2.), (-2., 0.), (0., 2.), (2., 4.6), (4.6, 9.2), (9.2, 1e9)]


def kind_of(k):
    """The question's kind from its name (probe_cert.questions): a new line at a node, an added lateral, a meter moved
    across a line, a line one child bigger or smaller (flip), anything else (a line removed, the load's place)."""
    for key, label in (("new at", "new line"), ("add ", "added lateral"), (" meter ", "meter move"),
                       (" flip ", "child flip")):
        if key in k:
            return label
    return "other"


def points(paths, kind=None):
    last, every = [], []
    for p in paths:
        for x in open(p):
            r = json.loads(x)
            for s in r.get("splits", {}).values():
                for day in s.get("days", []):
                    toward, final = {}, {}
                    for h in day.get("hourly", []):
                        if "toward" in h:
                            toward = {k: v[0] for k, v in h["toward"].items() if v and v[0] != 0}
                        gaps = {**(h.get("open") or {}), **(h.get("closed") or {})}
                        for k, g in gaps.items():
                            if k in toward and g is not None and (kind is None or kind_of(k) == kind):
                                every.append((g, toward[k] > 0))
                                final[k] = (g, toward[k] > 0)
                    last += final.values()
    return last, every


def report(label, pts):
    if not pts:
        print(label, "no points")
        return
    print("%s: %d questions with a MAST change" % (label, len(pts)))
    for lo, hi in BINS:
        sel = [ok for g, ok in pts if lo <= g < hi]
        if sel:
            mid = None if abs(lo) > 1e8 or abs(hi) > 1e8 else (lo+hi)/2
            lit = "" if mid is None else ", literal %.2f" % (1/(1+math.exp(mid)))
            print("   gap %s to %s: %d, right %.2f%s" % (lo if abs(lo) < 1e8 else "-inf", hi if abs(hi) < 1e8 else "inf",
                                                      len(sel), sum(sel)/len(sel), lit))

    def loglik(tau):
        s = 0.
        for g, ok in pts:
            z = max(-50., min(50., g/tau))
            p = 1/(1+math.exp(z))
            s += math.log(max(1e-12, p if ok else 1-p))
        return s
    grid = [.25*k for k in range(1, 161)]
    best = max(grid, key=loglik)
    print("   best tau %.2f (log-likelihood %.1f; tau 1: %.1f)" % (best, loglik(best), loglik(1.)))

    def loglik2(b, tau):                  # with an offset b: P(right) = 1 / (1 + exp((gap - b) / tau))
        s = 0.
        for g, ok in pts:
            z = max(-50., min(50., (g-b)/tau))
            p = 1/(1+math.exp(z))
            s += math.log(max(1e-12, p if ok else 1-p))
        return s
    b, tau = max(((b/4, t) for b in range(-16, 17) for t in grid[:40]), key=lambda bt: loglik2(*bt))
    need = b+tau*math.log(99)
    print("   with an offset: b %.2f, tau %.2f (log-likelihood %.1f); 99%% for the tree needs a gap of %.1f, and m = 4.6 "
          "gives %.3f" % (b, tau, loglik2(b, tau), need, 1-1/(1+math.exp((4.6-b)/tau))))


def cheap_form(paths, skip=()):
    """I3's cheap form at the day's end: the best-scored question at the last hour, taken when it leads the working tree
    (gap < 0, below the margin the day needs); its MAST change against the truth (toward), per day. `skip`: question
    kinds never taken."""
    took, gain, lose, never = 0, 0, 0, 0
    for p in paths:
        for x in open(p):
            r = json.loads(x)
            for s in r.get("splits", {}).values():
                for day in s.get("days", []):
                    toward, gaps = {}, {}
                    for h in day.get("hourly", []):
                        if "toward" in h:
                            toward = {k: v[0] for k, v in h["toward"].items() if v}
                        gaps = {**(h.get("open") or {}), **(h.get("closed") or {})}
                    ahead = {k: g for k, g in gaps.items() if g is not None and g < 0 and kind_of(k) not in skip}
                    if not ahead:
                        never += 1
                        continue
                    k = min(ahead, key=ahead.get)
                    t = toward.get(k)
                    took += 1
                    if t is not None and t > 0:
                        gain += t
                    elif t is not None and t < 0:
                        lose -= t
    print("cheap form at the day's end%s: %d days with a question ahead (%d without); MAST +%d meters, -%d meters "
          "(one edit each, against the questions' tree)" % (
              " without %s" % ", ".join(skip) if skip else "", took, never, gain, lose))


if __name__ == "__main__":
    last, every = points(sys.argv[1:])
    report("last hour of each day", last)
    report("all hours", every)
    for kind in ("new line", "added lateral", "meter move", "child flip", "other"):
        report("last hour, %s" % kind, points(sys.argv[1:], kind)[0])
    cheap_form(sys.argv[1:])
    cheap_form(sys.argv[1:], skip=("new line",))
