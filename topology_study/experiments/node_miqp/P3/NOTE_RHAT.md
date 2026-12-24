# A solver fault in the simple builders' input on three real feeders (found 2026-12-23)

**In one sentence.** On feeders F34, F95 and (once) F83, Gurobi returned a wrong solution of the small least-squares problem from which six
of the nine simple builders make their trees, mostly while reporting "optimal"; none of the 1248 data sets of the paper's 96 cases is affected (288 passive, 960 with a probing day).

## What was found

- Two jobs of the probing test (F34, draw 0, six passive days; PROP and SB) stopped with "R-hat QP ended with status 12" (numerical trouble), after
  the second, careful try that the code makes since 2026-12-06.
- The problem ("R-hat"): estimate from the loads and voltages how much path each pair of meters shares. RNJ, NJ, RG and three clustering builders use it. SB's
  and PROP's first tree take lines from all nine builders.
- A direct test then showed something worse than a stop. On F34 the solver says "optimal" (or "suboptimal", which the code accepts), but the returned values fit the data 4 to 51 times worse
  than the objective it reports. The code did not compare the two.
- **When it happens.** The feeder has meters without any load, so parts of the problem are free, and one meter with a load below about 1/1000 of the median. Every
  wrong case has both. This is a pattern, not a proof.
- Dual simplex, another method of the same solver, solves the same problems soundly in 3 to 65 seconds, F34's failed one included.

## Which results are touched

| Data | Checked directly | Wrong |
|---|---|---|
| The paper's 96 cases, 5, 6 and 8 days | 288 of 288 (finished 20:56 UTC); the fit equals the reported objective to 4e-10 | 0 |
| The paper's probing days, every rule (the 960 data sets of the transfer test, 5 + 1 days) | 960 of 960 (finished 22:54 UTC), each with the md5 of the data that the test used; the fit equals the reported objective to 5e-7 | 0 |
| Seven real feeders, 8, 12, 16 days (the passive test) | 42 of 42 | 9: F34 at every length (6), F95 at 8 days (2), F83 draw 1 at 12 days (1) |
| Seven real feeders, 5 and 6 days (the probing test) | 28 of 28 | 8: F34 (4, one of them stopped) and F95 (4) |

- In the paper's cases the smallest load is 1/200 of the median at 5 days, about four times the largest value at which the fault was seen. The four additional layouts are further away (1/42).
- **Size of the effect.** With the sound solution single builder trees on F34 and F95 keep up to 13 meters more or 8 fewer, of 78 or 74. RNJ
  and RG on the real feeders are therefore not systematically too low. What it does to SB and PROP on F34 and F95 is not known without running them again. F83 was exact already.
- Not checked directly: the robustness conditions, the additional layouts, and E15's earlier rows on these feeders. E15 met the stop on F34 on 2026-12-06
  (EXPERIMENTS.md); the silent wrong answers were not noticed then.
- PROP's search, its scores and its certificates do not use R-hat. A wrong R-hat gives it a poorer first tree, not a wrong score.

## A second, harmless observation

Plain RNJ (no tolerance) and tuned RNJ are sensitive to rounding: on F83 a change of 4e-8 in the input changes 19 of 22 lines of its tree. Many shared paths are exactly zero there, and
ties are broken by the last digits. Other builders did not change. This is a property of RNJ, not of the solver.

## State

- A repair is written and tested: `remaining/rhat_repair.py`, in use since 2026-12-24 for the two repeat groups only. It leaves `r_hat` and every sound answer alone. It takes dual simplex where the answer does not
  have the objective that the solver reports, or where the solver stops.
- **Gate (2026-12-24 02:36 UTC): passed.** All 17 faulty data sets are repaired (16 in this test; F34, draw 0, 6 days on 2026-12-23 with the same code) and three sound ones come back equal to the last bit.
- RFR (the 18 passive runs) is done since 06:48 UTC: PROP 69.3 / 77.8 / 82.5 -> 70.9 / 77.8 / 82.5%, SB 44.5 / 46.1 / 48.8 -> 44.5 / 45.5 / 47.5%, no verdict changes (`READ_REAL_FEEDERS.md`). EDP3 (the 20 probing jobs of F34 and F95) runs.
- The logged probing days of the five other feeders (20 data sets, with and without orders) were tested too: all sound.
- **Decided (the user, 2026-12-24: "Repair and repeat"): (a)**, groups RFR and EDP3, registered at the end of `remaining/PLAN_REMAINING.md`. The choice was: (a) use the repair and repeat the touched runs: 18 passive runs (PROP and SB on the nine data sets, about 33 job-h) and the 20 held probing jobs (93 job-h,
  already in the plan of 240); or (b) leave F34 and F95 out of the probing test and keep the passive results with this note.
