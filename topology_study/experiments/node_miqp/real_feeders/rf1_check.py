"""RF1's checks of the cases (PLAN_RF.md, section 2). No solver.

  old BASE.jsonl     the 48 cases of 2026-12-23 keep their fingerprints under the new interface (threshold 1 milliohm), and at
                     0.5 milliohm where the feeder does not change
  nested             20 days: the first 8, 12, 16 days equal the shorter cases bit for bit; nothing after hour 480 is used
  same               network, truth and readings of every case at 0.5 against 1.0 milliohm"""

import sys

import numpy as np

import real_feeders as RF
import rf_cases as C


def parts(x):
    f = C.make(*x)
    return f, C.history(f)


def old(base):
    B, _ = RF.load_base(base)
    n = [0, 0, 0]
    for x in C.FEEDERS+C.APART:
        for k in C.DRAWS:
            for d in RF.DAYS:
                want = B[RF.case_id(x, k, d)]
                f, data = parts((x, k, d, None, C.OLD))
                assert f.name == want["name"] and f.start == want["start"] and type(f).__name__ == "FeederCase"
                n[0] += RF.same_data(RF.fingerprint(data), want["fingerprint"])
                g, new = parts((x, k, d, None, C.NEW))
                same = g.roots == f.roots and g.drop == f.drop
                n[1] += same
                n[2] += same and C.digest(new) == C.digest(data)
                if not same:
                    print(f"  {x} draw {k}, {d} days: the network differs at 0.5 milliohm")
    print(f"old cases rebuilt with their fingerprint: {n[0]} of 48; unchanged by 0.5 milliohm: {n[1]}, of them with equal readings: {n[2]}")
    return n[0] == 48 and n[1] == n[2]


def nested():
    ok = True
    for x in C.FEEDERS+C.APART:
        for k in C.DRAWS:
            f, long = parts((x, k, 20))
            assert type(f).__name__ == "PassiveCase" and f.hours == 480 and len(long["P"]) == 480
            for d in (8, 12, 16):
                g, short = parts((x, k, d))
                eq = C.digest(long, 24*d) == C.digest(short)
                near = max(float(np.abs(long[q][:24*d]-short[q]).max()) for q in C.KEYS)
                ok &= eq
                if not eq:
                    print(f"  {x} draw {k}: the first {d} days differ by up to {near:.1e}")
    # nothing after the record's 480th hour is read: a changed 481st value changes nothing
    from ptid.runs import main_cases as mc
    keep = mc.pool_profiles
    f = C.make("F83", 0, 20)

    def with_loads(change):                              # demand() looks pool_profiles up in main_cases at call time
        mc.pool_profiles = lambda pool: change(keep(pool))
        try:
            return C.digest(C.history(C.make("F83", 0, 20)))
        finally:
            mc.pool_profiles = keep
    a = with_loads(lambda x: x)
    b = with_loads(lambda x: np.hstack([x[:, :480], np.full((f.n, 1), 1e6)]))
    c = with_loads(lambda x: np.hstack([x[:, :479], x[:, 479:480]*1.5+.1, x[:, 480:]]))      # control: the 480th value counts
    print(f"nested 8, 12, 16 in 20 days: {'equal in every case' if ok else 'NOT equal'}; the 481st value is "
          f"{'not used' if a == b else 'USED'} (control, other loads change the readings: {a != c})")
    return ok and a == b and a != c


def same():
    for x in C.FEEDERS+C.APART:
        out = []
        for ohm in (C.OLD, C.NEW):
            f, data = parts((x, 0, 8, 0, ohm))
            out.append((f.truth()[0], f.roots, f.drop, C.digest(data)))
        a, b = out
        new = [len(q) for q in b[0] if q not in a[0]]
        print(f"{x}: {len(a[0])} -> {len(b[0])} true lines, new ones with {new} customers; dropped buses {len(a[2])} -> {len(b[2])}; readings "
              f"{'equal' if a[3] == b[3] else 'differ'}")
    return True


if __name__ == "__main__":
    good = dict(old=lambda: old(sys.argv[2]), nested=nested, same=same)[sys.argv[1]]()
    print("PASSED" if good else "FAILED")
    sys.exit(0 if good else 1)
