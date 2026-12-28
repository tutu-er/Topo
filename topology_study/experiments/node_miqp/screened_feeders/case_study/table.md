# Two selected real-feeder cases: MAST accuracy with and without probing

Written by `case_study.py table`. F101 and F34, scenario 0, load x 3. **Selected illustrative cases** (`README.md`): not an average and not a proof. MAST accuracy, % (customers kept / all).

| feeder | customers | PROP 5+0 | NOORD 5+1 | PROP 5+1 | gain of the orders (PROP - NOORD), points | gain of the probing day (PROP 5+1 - 5+0), points |
|---|---:|---:|---:|---:|---:|---:|
| F101 | 39 | 51.3 (20) | 51.3 (20) | 89.7 (35) | **+38.5** | +38.5 |
| F34 | 61 | 59.0 (36) | 59.0 (36) | 73.8 (45) | **+14.8** | +14.8 |

PROP 5+0: five days of readings. NOORD 5+1: a sixth day without orders. PROP 5+1: the same sixth day with orders. Same demand, noise and start tree in both days.

Behind these numbers:

| feeder | method | true lines found exactly | false lines | certified true / false lines | solver problems of the tree searches stopped at a limit / all |
|---|---|---:|---:|---:|---:|
| F101 | PROP 5+0 | 2 of 5 | 2 | 1 / 0 | 0 / 24 |
| F101 | NOORD 5+1 | 3 of 5 | 1 | 1 / 0 | 2 / 47 |
| F101 | PROP 5+1 | 3 of 5 | 2 | 1 / 0 | 0 / 38 |
| F34 | PROP 5+0 | 4 of 7 | 1 | 2 / 0 | 0 / 47 |
| F34 | NOORD 5+1 | 4 of 7 | 1 | 2 / 0 | 0 / 66 |
| F34 | PROP 5+1 | 4 of 7 | 2 | 3 / 0 | 0 / 96 |

| feeder | orders | customers with orders | CNY committed / settled | kWh delivered |
|---|---:|---:|---:|---:|
| F101 | 69 | 16 of 25 microgrids | 486 / 450 | 248.1 |
| F34 | 121 | 16 of 44 microgrids | 1207 / 1180 | 513.4 |

How well the readings support each true line: what the score H gets worse by when the line is taken out of the true tree (m = 4.6 counts as decided; below 0 the readings do not show the line).

| feeder | line | customers | PROP 5+0 | NOORD 5+1 | PROP 5+1 | found exactly by |
|---|---|---:|---:|---:|---:|---|
| F101 | A | 38 | +0.3 | +0.2 | +1.1 | PROP 5+1 |
| F101 | B | 19 | +21.2 | +24.9 | +31.5 | all three |
| F101 | C | 19 | +828.4 | +901.8 | +905.5 | all three |
| F101 | D | 10 | +10.2 | +13.1 | +11.8 | NOORD 5+1 |
| F101 | E | 9 | +16.9 | +18.1 | +18.3 | none |
| F34 | A | 51 | +362.9 | +488.1 | +567.8 | all three |
| F34 | B | 40 | +363.6 | +435.5 | +499.8 | all three |
| F34 | C | 28 | +7011.5 | +8452.9 | +8768.3 | all three |
| F34 | D | 12 | +1.5 | +0.7 | +16.6 | none |
| F34 | E | 12 | +211.9 | +230.6 | +237.1 | all three |
| F34 | F | 11 | +3.0 | +0.6 | +16.6 | none |
| F34 | G | 10 | -7.0 | -7.2 | -7.2 | none |
