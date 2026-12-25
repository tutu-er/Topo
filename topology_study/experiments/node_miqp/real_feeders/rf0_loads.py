"""RF0.2 and RF0.4: the customers' loads of the seven feeders over the 20 days, and the record's length (PLAN_RF.md, section 2). No fits.

Loads as simulated: the record times 3 (E15's assumption), cut at the fuse. `quiet` customers have a mean below 5% of the feeder's median."""

from __future__ import annotations

import json

import numpy as np

import rf_cases as C
from rf_model import MIRROR


def main():
    from ptid.runs import main_cases as mc
    out = {}
    print("feeder  customers  mean kW: median  largest  zero all 20 days  quiet  sd kW: median   correlation of two customers: median  90%   days alike   share of the variance in the daily pattern")
    for x in C.FEEDERS:
        f = C.make(x, 0, 20, 0, C.NEW)
        p = mc.pool_profiles(f.pool)
        assert p.shape[1] == 481
        p = p[:, :480]
        kw = np.minimum(3*p, np.array(f.fuse_kw())[:, None])
        mean, sd = kw.mean(1), kw.std(1)
        live = sd > 0
        R = np.corrcoef(kw[live])
        r = R[np.triu_indices(live.sum(), 1)]
        day = kw.reshape(f.n, 20, 24)
        pattern = day.mean(1, keepdims=True)
        share = float(((pattern-pattern.mean(2, keepdims=True))**2).sum()*20/((kw-mean[:, None])**2).sum())
        total = day.sum(0)
        alike = np.corrcoef(total)[np.triu_indices(20, 1)]
        same = sum(np.array_equal(day[:, a], day[:, b]) for a in range(20) for b in range(a))
        v = dict(n=f.n, mean=mean.tolist(), sd=sd.tolist(), zero=int((~live).sum()), quiet=int((mean < .05*np.median(mean)).sum()), corr_median=float(np.median(r)), corr_90=float(np.quantile(r, .9)),
                 day_alike=float(np.median(alike)), pattern_share=share, repeated_days=same, cut_hours=int((3*p > np.array(f.fuse_kw())[:, None]).sum()))
        # truth's groups: quiet customers in each terminal line
        ends = [t for t in f.truth()[0] if not any(set(s) < set(t) for s in f.truth()[0])]
        v["ends"] = [dict(customers=len(t), quiet=int((mean[list(t)] < .05*np.median(mean)).sum()), top_share=float(np.sort(sd[list(t)]**2)[::-1][:1].sum()/(sd[list(t)]**2).sum())) for t in ends]
        out[x] = v
        print(f"{x:6s} {f.n:9d} {np.median(mean):16.2f} {mean.max():8.2f} {v['zero']:17d} {v['quiet']:6d} {np.median(sd):14.2f} {v['corr_median']:38.2f} {v['corr_90']:5.2f} {v['day_alike']:11.2f} {share:20.2f}"
              f"   repeated days {same}, hours cut by the fuse {v['cut_hours']}; terminal lines (customers/quiet/share of the largest customer's variance): "
              + ", ".join(f"{e['customers']}/{e['quiet']}/{e['top_share']:.2f}" for e in v["ends"]))
    (MIRROR/"RFX"/"loads.json").write_text(json.dumps(out))


if __name__ == "__main__":
    main()
