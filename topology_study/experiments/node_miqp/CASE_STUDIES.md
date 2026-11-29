# Case studies of the paper: structure and plan (2026-11-29)

One main case set carries the paper's results. A few supporting tests explain the mechanism and its limits.
Development runs and the registered confirmation are kept apart: the design and the method are fixed on development
seeds 81-82 and then run once on fresh seeds.

## The main case set (N11, `ptid/runs/main_cases.py`)

Street-cabinet feeders near the transformer:

- **Layout:** PCC, a trunk of 0.016 ohm, then a cabinet with 12, 16 or 20 children.
- **Children** (drawn per child from the seed):
  - 15% single homes;
  - 55% laterals of 3-4 homes;
  - 30% laterals with a 3-home sub-lateral and 1-2 more homes.
- **Root lines:** a short cable of 2.5 or 3.5 milliohm to a bus feeding 70% of the children (one); or 80% with a
  second line feeding 50% inside it (chain); or none (control).
- **Data:** 8 days of hourly readings from an AC power flow with meter errors (as every N test).
- **Truth:** known by construction. Counted lines: those with positive true evidence.
- **Grid per seed:** 15 feeders: 3 widths, by 5 feeders (1 control, 2 one, 2 chain). That gives 18 root lines and
  3 controls per seed.

Methods compared on the same feeders and the same data:

| name | what |
| --- | --- |
| builders | the nine starting trees (NJ, RNJ, RG, volt_m and the others) |
| basic | Algorithm 1 without the node MIQP (wide junctions are not searched) |
| proposed | Algorithm 1 with the node MIQP at junctions over 9 children (warm start from a quick incumbent, extended-BIC price gamma 0.5, line swap), 'mid' solver limits |
| proposed + probing | Algorithm 2 on the proposed tree at equal data: 8 + 0 against 7 + 1 and 6 + 2 (probing days replace passive days) |

Certificate everywhere: the node flip test (the line beats the flat junction and every other union by m = 4.6) and the
one-meter check (no tree with one meter moved across the line's boundary within m).

## Main experiment: identification on the main case set

**Question:** on feeders with short root lines at wide cabinets, how much does each step add?
- the node MIQP over the builders and over the basic method;
- probing over passive data of the same length.

**Cases:** the registered confirmation set, 4 fresh seeds (91-94): 60 feeders, 72 root lines, 12 controls. Six seeds
if time allows.

**Outputs:**

| item | content |
| --- | --- |
| Table 1, accuracy | grouping F1, missed and extra lines, wrong decided lines: each builder, basic, proposed, proposed + probing |
| Table 2, root lines | found and certified root lines by width (12/16/20) and kind (one/chain): best builder, builder pool, basic, proposed, proposed + probing |
| Figure 1, the ladder | certified root lines from basic to proposed to proposed + 1 and + 2 probing days at equal data, with cost per feeder |
| Controls | no false root line in any arm |

Predictions are written before the run (registration in `main_cases.py`):
1. Proposed finds more root lines than basic (paired sign test, p < 0.05) and than every builder's tree.
2. At equal data, probing certifies more root lines than 8 + 0 (paired, p < 0.05).
3. No wrong decided line in any arm; no false root line in the controls.
4. Proposed's F1 is at least basic's and above every builder's.
5. The gain over basic appears at each width.

## Supporting experiments

| | question | cases | status |
| --- | --- | --- | --- |
| S1, exactness and scale | Does the node MIQP give the same best union and runner-up as enumeration, and how does time grow with width? | cabinets of the main design with the root line removed, 8 to 20 children; enumeration up to 16 | to run (N1 already shows 54 of 54 on node_study junctions) |
| S2, reliability of the certificate | Are certified lines right across evidence levels, and what happens without the flip test? | N2's 240 junctions with set evidence bands (0 wrong with the flip test, 30 without) | done |
| S3, a second layout | Does the gain repeat on a different feeder family? | N8's 80 feeders (registered: 57 against 47 root lines, p = 0.041) and N9's ladder | done |
| S4, robustness | How do results change with noisier meters, loads that move together, and fewer days? | main design, one or two seeds per setting | to run after the main experiment |
| S5, realistic feeders | Does the method cost anything where junctions are narrow? | case library twins and the 33 real EU LV feeders (no junction over 9 children; F1 against the builders) | partly done (RESULTS.md); optional |

## Order in the paper

1. **Setup:** the main case set, methods, metrics, limits.
2. **Main experiment:** Tables 1-2 and Figure 1.
3. **How it works:** one feeder traced, where builders and basic miss the root line, and proposed finds and certifies
   it; one probing day traced for an open line.
4. **Exactness and scale (S1).**
5. **Reliability and a second layout (S2, S3).**
6. **Robustness (S4).** Limits: synthetic feeders; real EU LV feeders have narrow junctions (S5).

## Work left, in order

1. N11 development, seed 81: basic and proposed (running), then the probing ladder.
2. Freeze Algorithm 2 (with N10's results on N8's feeders).
3. Register the predictions above; run the confirmation on seeds 91-94 once (about 1.5 days on this PC).
4. S1 and S4.
5. Write the section.
