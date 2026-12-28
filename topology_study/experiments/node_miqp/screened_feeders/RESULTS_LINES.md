# SF: why lines are missed

Written by `sf_lines.py show`; rules of PLAN_SF.md, section 8. dH = H(true tree with this one error) - H(true tree): above 0 the data prefer the truth.

## Causes of PROP's wrong lines, passive runs

An event is a group of missing and false lines that belong together.

| cases | runs | events | search | limited excitation | structural price | random noise | fixed meter errors | model mismatch |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| x 1, 20 days, all | 14 | 34 | 2 | 12 | 10 | 10 | 0 | 0 |
| x 1, 20 days, F100 | 2 | 5 | 0 | 0 | 4 | 1 | 0 | 0 |
| x 1, 20 days, F101 | 2 | 7 | 1 | 1 | 3 | 2 | 0 | 0 |
| x 1, 20 days, F34 | 2 | 6 | 1 | 4 | 1 | 0 | 0 | 0 |
| x 1, 20 days, F36 | 2 | 3 | 0 | 1 | 2 | 0 | 0 | 0 |
| x 1, 20 days, F397 | 2 | 3 | 0 | 0 | 0 | 3 | 0 | 0 |
| x 1, 20 days, F83 | 2 | 2 | 0 | 0 | 0 | 2 | 0 | 0 |
| x 1, 20 days, F95 | 2 | 8 | 0 | 6 | 0 | 2 | 0 | 0 |
| x 1, 8 days, all | 14 | 39 | 1 | 23 | 6 | 9 | 0 | 0 |
| x 1, 8 days, F100 | 2 | 5 | 0 | 3 | 0 | 2 | 0 | 0 |
| x 1, 8 days, F101 | 2 | 8 | 0 | 3 | 5 | 0 | 0 | 0 |
| x 1, 8 days, F34 | 2 | 7 | 0 | 5 | 0 | 2 | 0 | 0 |
| x 1, 8 days, F36 | 2 | 6 | 0 | 5 | 1 | 0 | 0 | 0 |
| x 1, 8 days, F397 | 2 | 4 | 0 | 2 | 0 | 2 | 0 | 0 |
| x 1, 8 days, F83 | 2 | 2 | 1 | 0 | 0 | 1 | 0 | 0 |
| x 1, 8 days, F95 | 2 | 7 | 0 | 5 | 0 | 2 | 0 | 0 |
| x 1, M-Adaptive, 20 days, all | 16 | 50 | 3 | 23 | 8 | 16 | 0 | 0 |
| x 1, M-Adaptive, 20 days, F101 | 4 | 15 | 1 | 3 | 5 | 6 | 0 | 0 |
| x 1, M-Adaptive, 20 days, F34 | 4 | 13 | 1 | 8 | 2 | 2 | 0 | 0 |
| x 1, M-Adaptive, 20 days, F397 | 4 | 7 | 1 | 0 | 1 | 5 | 0 | 0 |
| x 1, M-Adaptive, 20 days, F95 | 4 | 15 | 0 | 12 | 0 | 3 | 0 | 0 |
| x 1, M-Adaptive, 8 days, all | 16 | 50 | 3 | 25 | 8 | 14 | 0 | 0 |
| x 1, M-Adaptive, 8 days, F101 | 4 | 16 | 1 | 7 | 8 | 0 | 0 | 0 |
| x 1, M-Adaptive, 8 days, F34 | 4 | 16 | 1 | 8 | 0 | 7 | 0 | 0 |
| x 1, M-Adaptive, 8 days, F397 | 4 | 4 | 0 | 0 | 0 | 4 | 0 | 0 |
| x 1, M-Adaptive, 8 days, F95 | 4 | 14 | 1 | 10 | 0 | 3 | 0 | 0 |
| x 1, M-Adaptive, 6 days, all | 16 | 54 | 3 | 27 | 7 | 17 | 0 | 0 |
| x 1, M-Adaptive, 6 days, F101 | 4 | 15 | 1 | 10 | 4 | 0 | 0 | 0 |
| x 1, M-Adaptive, 6 days, F34 | 4 | 16 | 0 | 6 | 0 | 10 | 0 | 0 |
| x 1, M-Adaptive, 6 days, F397 | 4 | 9 | 2 | 4 | 2 | 1 | 0 | 0 |
| x 1, M-Adaptive, 6 days, F95 | 4 | 14 | 0 | 7 | 1 | 6 | 0 | 0 |
| x 3, 20 days, all | 14 | 25 | 3 | 1 | 6 | 15 | 0 | 0 |
| x 3, 20 days, F100 | 2 | 3 | 0 | 0 | 0 | 3 | 0 | 0 |
| x 3, 20 days, F101 | 2 | 1 | 1 | 0 | 0 | 0 | 0 | 0 |
| x 3, 20 days, F34 | 2 | 5 | 0 | 0 | 2 | 3 | 0 | 0 |
| x 3, 20 days, F36 | 2 | 6 | 1 | 1 | 2 | 2 | 0 | 0 |
| x 3, 20 days, F397 | 2 | 3 | 0 | 0 | 0 | 3 | 0 | 0 |
| x 3, 20 days, F83 | 2 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| x 3, 20 days, F95 | 2 | 7 | 1 | 0 | 2 | 4 | 0 | 0 |
| x 3, 8 days, all | 14 | 28 | 1 | 6 | 7 | 14 | 0 | 0 |
| x 3, 8 days, F100 | 2 | 3 | 0 | 0 | 0 | 3 | 0 | 0 |
| x 3, 8 days, F101 | 2 | 1 | 0 | 0 | 0 | 1 | 0 | 0 |
| x 3, 8 days, F34 | 2 | 5 | 0 | 3 | 1 | 1 | 0 | 0 |
| x 3, 8 days, F36 | 2 | 7 | 0 | 2 | 2 | 3 | 0 | 0 |
| x 3, 8 days, F397 | 2 | 5 | 0 | 0 | 0 | 5 | 0 | 0 |
| x 3, 8 days, F83 | 2 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| x 3, 8 days, F95 | 2 | 7 | 1 | 1 | 4 | 1 | 0 | 0 |

## Every true line missed at 5 + 0 on the M cases: dH

| feeder | scenario | customers | error at 5 + 0 | 5 days | 6 days | NOORD 5 + 1 | PROP 5 + 1 | 20 days | line price part | width price | added by the orders | found: 6 + 0 / NOORD / PROP 5 + 1 / 20 + 0 |
|---|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| F101 | 0 | 38 | no line there | -5.8 | -5.6 | -5.6 | -5.4 | -4.1 | -6.8 | 0.5 | +0.2 | no / no / no / no |
| F101 | 0 | 19 | no line there | -4.5 | -2.6 | -2.6 | -1.3 | -2.0 | -6.8 | 6.9 | +1.3 | no / no / no / no |
| F101 | 0 | 10 | no line there | -6.6 | -6.6 | -6.6 | -6.7 | -2.7 | -6.8 | 3.8 | +0.0 | no / no / no / no |
| F101 | 0 | 9 | no line there | -4.7 | -4.9 | -4.9 | -4.8 | -5.3 | -6.8 | 3.5 | +0.2 | no / no / no / no |
| F101 | 1 | 38 | no line there | -6.3 | -6.2 | -6.2 | -6.1 | -8.2 | -6.7 | 0.5 | +0.1 | no / no / no / no |
| F101 | 1 | 19 | no line there | -4.2 | -3.9 | -3.9 | -3.4 | +8.1 | -6.7 | 6.9 | +0.5 | no / no / no / no |
| F101 | 1 | 10 | no line there | -3.6 | -5.1 | -5.1 | -4.2 | -0.9 | -6.7 | 3.8 | +0.9 | no / no / no / no |
| F101 | 1 | 9 | no line there | -2.0 | -1.2 | -1.2 | -1.0 | -0.3 | -6.7 | 3.5 | +0.2 | no / no / no / no |
| F101 | 2 | 38 | no line there | -5.3 | -5.2 | -5.2 | -4.9 | -4.6 | -6.6 | 0.5 | +0.4 | no / no / no / no |
| F101 | 2 | 19 | no line there | -1.6 | +0.4 | +0.4 | +2.8 | +0.8 | -6.6 | 6.9 | +2.5 | no / no / no / no |
| F101 | 2 | 10 | no line there | -6.4 | -6.4 | -6.4 | -6.6 | -4.7 | -6.6 | 3.8 | -0.0 | no / no / no / no |
| F101 | 2 | 9 | no line there | -4.1 | -4.2 | -4.2 | -4.3 | -5.6 | -6.6 | 3.5 | -0.0 | no / no / no / no |
| F101 | 3 | 38 | no line there | -5.2 | -4.8 | -4.8 | -4.6 | -8.2 | -6.7 | 0.5 | +0.3 | no / no / no / no |
| F101 | 3 | 19 | no line there | -5.0 | -4.7 | -4.7 | -4.3 | +9.8 | -6.7 | 6.9 | +0.5 | no / no / no / no |
| F101 | 3 | 10 | no line there | -3.3 | -4.7 | -4.7 | -5.5 | -0.4 | -6.7 | 3.8 | -0.7 | no / no / no / no |
| F101 | 3 | 9 | no line there | -1.9 | -1.0 | -1.0 | -0.9 | -0.1 | -6.7 | 3.5 | +0.2 | no / no / no / no |
| F34 | 0 | 11 | 48 customers instead | -2.5 | -3.5 | -3.5 | -1.0 | +22.8 | -7.3 | 4.5 | +2.6 | no / no / no / no |
| F34 | 0 | 51 | 48 customers instead | -2.5 | -3.5 | -3.5 | -1.0 | +22.8 | -7.3 | 1.6 | +2.6 | no / no / no / no |
| F34 | 0 | 12 | 39 customers instead | -5.2 | -5.4 | -5.4 | +0.2 | +25.9 | -7.3 | 4.9 | +5.7 | no / no / no / no |
| F34 | 0 | 40 | 39 customers instead | -5.2 | -5.4 | -5.4 | +0.2 | +25.9 | -7.3 | 0.5 | +5.7 | no / no / yes / yes |
| F34 | 0 | 12 | 12 customers instead | -1.7 | -0.4 | -0.4 | +2.8 | +14.0 | +0.0 | 9.7 | +3.2 | no / no / no / yes |
| F34 | 0 | 10 | no line there | -7.3 | -7.5 | -7.5 | -7.6 | -8.6 | -7.3 | 3.8 | +0.0 | no / no / no / no |
| F34 | 1 | 12 | no line there | -3.8 | -2.1 | -2.1 | +0.0 | +1.4 | -7.3 | 4.5 | +2.2 | no / no / no / no |
| F34 | 1 | 12 | 13 customers instead | -5.0 | -3.6 | -3.6 | -2.0 | +8.1 | +0.0 | 9.7 | +1.7 | no / no / no / no |
| F34 | 1 | 11 | no line there | -7.0 | -6.9 | -6.9 | -6.9 | -6.6 | -7.3 | 4.2 | +0.1 | no / no / no / no |
| F34 | 1 | 10 | no line there | -7.3 | -7.4 | -7.4 | -7.5 | -8.7 | -7.3 | 3.8 | -0.0 | no / no / no / no |
| F34 | 2 | 11 | 48 customers instead | -4.5 | -5.6 | -5.6 | -1.7 | +31.5 | -7.3 | 4.5 | +3.9 | no / no / no / no |
| F34 | 2 | 51 | 48 customers instead | -4.5 | -5.6 | -5.6 | -1.7 | +31.5 | -7.3 | 1.6 | +3.9 | no / no / no / yes |
| F34 | 2 | 12 | 39 customers instead | -5.3 | -6.3 | -6.3 | -2.2 | +19.4 | -7.3 | 4.9 | +4.2 | no / no / no / no |
| F34 | 2 | 40 | 39 customers instead | -5.3 | -6.3 | -6.3 | -2.2 | +19.4 | -7.3 | 0.5 | +4.2 | no / no / yes / yes |
| F34 | 2 | 12 | 12 customers instead | -0.6 | +0.4 | +0.4 | +4.7 | +9.1 | +0.0 | 9.7 | +4.3 | no / no / yes / yes |
| F34 | 2 | 10 | no line there | -7.3 | -7.5 | -7.5 | -7.6 | -8.5 | -7.3 | 3.8 | +0.0 | no / no / no / no |
| F34 | 3 | 10 | 52 customers instead | -10.8 | -11.0 | -11.0 | -11.8 | +0.5 | -7.1 | 4.2 | -0.6 | no / no / no / no |
| F34 | 3 | 51 | 52 customers instead | -10.8 | -11.0 | -11.0 | -11.8 | +0.5 | -7.1 | 0.5 | -0.6 | no / no / no / yes |
| F34 | 3 | 11 | 41 customers instead | -7.3 | -5.8 | -5.8 | -6.4 | +14.3 | -7.1 | 4.5 | -0.5 | no / no / no / no |
| F34 | 3 | 40 | 41 customers instead | -7.3 | -5.8 | -5.8 | -6.4 | +14.3 | -7.1 | 0.5 | -0.5 | yes / yes / yes / yes |
| F34 | 3 | 12 | no line there | -3.6 | -2.2 | -2.2 | -1.3 | -0.1 | -7.1 | 4.5 | +1.1 | no / no / no / no |
| F34 | 3 | 12 | 13 customers instead | -4.9 | -3.0 | -3.0 | +0.5 | +11.9 | +0.0 | 9.7 | +3.5 | no / no / no / yes |
| F397 | 0 | 11 | 26 customers instead | -26.4 | -19.2 | -19.2 | -7.1 | +92.7 | -7.5 | 20.4 | +12.1 | no / no / no / no |
| F397 | 0 | 31 | 26 customers instead | -26.4 | -19.2 | -19.2 | -7.1 | +92.7 | -7.5 | 20.4 | +12.1 | no / no / no / no |
| F397 | 0 | 47 | 26 customers instead | -26.4 | -19.2 | -19.2 | -7.1 | +92.7 | -7.5 | 20.4 | +12.1 | no / no / no / no |
| F397 | 1 | 11 | 36 customers instead | -28.5 | -25.0 | -25.0 | -14.2 | +21.1 | -14.6 | 20.4 | +10.9 | no / no / no / no |
| F397 | 1 | 31 | 36 customers instead | -28.5 | -25.0 | -25.0 | -14.2 | +21.1 | -14.6 | 20.4 | +10.9 | no / no / no / no |
| F397 | 1 | 47 | 36 customers instead | -28.5 | -25.0 | -25.0 | -14.2 | +21.1 | -14.6 | 20.4 | +10.9 | no / no / no / no |
| F397 | 2 | 11 | 30 customers instead | -26.3 | -22.7 | -22.7 | -16.8 | +50.8 | -15.1 | 20.4 | +6.0 | no / no / no / no |
| F397 | 2 | 31 | 30 customers instead | -26.3 | -22.7 | -22.7 | -16.8 | +50.8 | -15.1 | 20.4 | +6.0 | no / no / no / no |
| F397 | 2 | 47 | 30 customers instead | -26.3 | -22.7 | -22.7 | -16.8 | +50.8 | -15.1 | 10.4 | +6.0 | no / no / no / no |
| F397 | 3 | 11 | 8 customers instead | -17.7 | -1.6 | -1.6 | +5.3 | +67.2 | -15.3 | 20.4 | +6.9 | no / no / no / no |
| F397 | 3 | 31 | 8 customers instead | -17.7 | -1.6 | -1.6 | +5.3 | +67.2 | -15.3 | 20.4 | +6.9 | no / no / no / no |
| F397 | 3 | 47 | 8 customers instead | -17.7 | -1.6 | -1.6 | +5.3 | +67.2 | -15.3 | 20.4 | +6.9 | no / no / no / no |
| F95 | 0 | 16 | 43 customers instead | -11.4 | -2.7 | -2.7 | +8.5 | +24.4 | -7.7 | 6.2 | +11.2 | no / no / no / no |
| F95 | 0 | 45 | 43 customers instead | -11.4 | -2.7 | -2.7 | +8.5 | +24.4 | -7.7 | 1.2 | +11.2 | yes / yes / yes / yes |
| F95 | 0 | 12 | 28 customers instead | +1.0 | +2.2 | +2.2 | +16.0 | +30.5 | -15.4 | 10.4 | +13.7 | no / no / no / no |
| F95 | 0 | 17 | 28 customers instead | +1.0 | +2.2 | +2.2 | +16.0 | +30.5 | -15.4 | 9.7 | +13.7 | no / no / no / no |
| F95 | 0 | 29 | 28 customers instead | +1.0 | +2.2 | +2.2 | +16.0 | +30.5 | -15.4 | 0.5 | +13.7 | no / no / yes / yes |
| F95 | 0 | 16 | no line there | -6.8 | -6.7 | -6.7 | -7.0 | -7.0 | -7.7 | 5.9 | -0.3 | no / no / no / no |
| F95 | 1 | 16 | 47 customers instead | -8.5 | -3.9 | -3.9 | -3.9 | +41.1 | -7.3 | 6.2 | +0.1 | no / no / no / no |
| F95 | 1 | 45 | 47 customers instead | -8.5 | -3.9 | -3.9 | -3.9 | +41.1 | -7.3 | 1.2 | +0.1 | no / no / no / yes |
| F95 | 1 | 17 | no line there | -2.5 | -1.7 | -1.7 | +10.3 | +30.1 | -7.3 | 6.2 | +12.2 | no / no / no / no |
| F95 | 1 | 16 | no line there | -7.2 | -7.5 | -7.5 | -7.5 | -8.8 | -7.3 | 5.9 | +0.0 | no / no / no / no |
| F95 | 1 | 12 | no line there | -7.3 | -7.5 | -7.5 | -7.5 | -6.1 | -7.3 | 4.5 | +0.1 | no / no / no / no |
| F95 | 2 | 12 | 29 customers instead | -29.8 | -12.1 | -12.1 | +16.7 | +36.4 | -22.8 | 15.2 | +28.8 | no / no / no / no |
| F95 | 2 | 16 | 44 customers instead | -29.8 | -12.1 | -12.1 | +16.7 | +36.4 | -22.8 | 11.4 | +28.8 | no / no / no / no |
| F95 | 2 | 16 | 44 customers instead | -29.8 | -12.1 | -12.1 | +16.7 | +36.4 | -22.8 | 15.6 | +28.8 | no / no / no / no |
| F95 | 2 | 17 | 17 customers instead | -29.8 | -12.1 | -12.1 | +16.7 | +36.4 | -22.8 | 10.1 | +28.8 | no / no / no / yes |
| F95 | 2 | 29 | 29 customers instead | -29.8 | -12.1 | -12.1 | +16.7 | +36.4 | -22.8 | 9.7 | +28.8 | no / no / no / yes |
| F95 | 2 | 45 | 44 customers instead | -29.8 | -12.1 | -12.1 | +16.7 | +36.4 | -22.8 | 11.4 | +28.8 | yes / yes / yes / yes |
| F95 | 3 | 12 | 31 customers instead | -24.4 | -22.5 | -22.5 | -5.5 | +85.6 | -14.5 | 10.7 | +17.2 | no / no / no / no |
| F95 | 3 | 16 | 31 customers instead | -24.4 | -22.5 | -22.5 | -5.5 | +85.6 | -14.5 | 10.7 | +17.2 | no / no / no / no |
| F95 | 3 | 17 | 31 customers instead | -24.4 | -22.5 | -22.5 | -5.5 | +85.6 | -14.5 | 10.7 | +17.2 | no / no / no / no |
| F95 | 3 | 29 | 31 customers instead | -24.4 | -22.5 | -22.5 | -5.5 | +85.6 | -14.5 | 5.9 | +17.2 | no / no / no / yes |
| F95 | 3 | 16 | 46 customers instead | -8.6 | -10.1 | -10.1 | -10.5 | +10.5 | -7.3 | 6.2 | -0.4 | no / no / no / no |
| F95 | 3 | 45 | 46 customers instead | -8.6 | -10.1 | -10.1 | -10.5 | +10.5 | -7.3 | 0.5 | -0.4 | no / no / no / yes |

Summary. Lines that belong to one error have one dH, so dH is counted by error. dH > 0: the data prefer the truth.

| feeder | missed lines | errors | dH > 0: 5 days | 6 days | NOORD 5 + 1 | PROP 5 + 1 | 20 days | added by the orders, mean | by 14 more passive days, mean | lines found: 6 + 0 | NOORD 5 + 1 | PROP 5 + 1 | 20 + 0 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| F101 | 16 | 16 | 0 | 1 | 1 | 1 | 3 | +0.4 | +3.8 | 0 | 0 | 0 | 0 |
| F34 | 22 | 16 | 0 | 1 | 1 | 5 | 11 | +2.0 | +13.7 | 1 | 1 | 4 | 8 |
| F397 | 12 | 4 | 0 | 0 | 0 | 1 | 4 | +9.0 | +77.2 | 0 | 0 | 0 | 0 |
| F95 | 23 | 10 | 1 | 1 | 1 | 4 | 7 | +8.2 | +32.6 | 2 | 2 | 3 | 8 |
| all | 73 | 46 | 1 | 3 | 3 | 11 | 25 | +3.4 | +19.9 | 3 | 3 | 7 | 16 |

## The two searches of the day end (read after the results; not a registered comparison)

The day end searches twice on the same readings: once from new builder trees (N, what PROP 6 + 0 does) and once from the tree that led during the day (L), and keeps the lower H. Each cell: H less H(true tree) / customers kept.

| feeder | scenario | without orders: N | without orders: L | kept | with orders: N | with orders: L | kept |
|---|---:|---:|---:|---|---:|---:|---|
| F101 | 0 | -20.9 / 9 | -19.3 / 11 | N | -26.5 / 10 | -25.7 / 11 | N |
| F101 | 1 | -16.7 / 11 | -16.7 / 11 | N | -15.1 / 11 | -15.1 / 11 | N |
| F101 | 2 | -14.6 / 11 | -21.3 / 12 | L | -19.8 / 17 | -19.8 / 17 | N |
| F101 | 3 | -15.7 / 11 | -15.7 / 11 | N | -15.3 / 11 | -15.3 / 11 | N |
| F34 | 0 | -21.8 / 26 | -21.7 / 26 | N | -20.5 / 29 | -20.5 / 29 | N |
| F34 | 1 | -18.3 / 27 | -21.5 / 29 | L | -18.5 / 29 | -18.5 / 29 | N |
| F34 | 2 | -23.4 / 28 | -24.4 / 27 | L | -21.9 / 31 | -21.9 / 31 | N |
| F34 | 3 | -20.0 / 26 | -24.1 / 29 | L | -20.9 / 29 | -20.9 / 29 | N |
| F397 | 0 | -19.1 / 21 | -31.0 / 23 | L | -21.6 / 19 | -27.1 / 16 | L |
| F397 | 1 | -4.0 / 13 | -29.7 / 27 | L | -26.8 / 27 | -26.8 / 27 | N |
| F397 | 2 | -23.9 / 23 | -23.5 / 26 | N | -21.3 / 23 | -21.3 / 23 | N |
| F397 | 3 | -0.9 / 13 | -33.2 / 29 | L | -30.5 / 29 | -29.9 / 27 | N |
| F95 | 0 | -27.2 / 17 | -27.2 / 17 | N | -26.0 / 17 | -26.0 / 17 | N |
| F95 | 1 | -25.2 / 19 | -34.8 / 17 | L | -21.2 / 20 | -18.9 / 19 | N |
| F95 | 2 | -22.9 / 17 | -23.2 / 17 | L | -22.8 / 17 | -22.8 / 17 | N |
| F95 | 3 | -29.8 / 19 | -40.0 / 17 | L | -36.3 / 17 | -36.1 / 17 | N |

## Representative lines: the six questions

**F101, scenario 0, true line of 38 customers** (junction line; the 5 + 0 tree has no line there)

1. In the candidate pool: 6 + 0 6 days: 0 builders, generated 0, exchanged 0; 20 days: 1 builders, generated 0, exchanged 0; day end no.
2. As a probing question: the line itself in 0 hours (a question adds 2 to 4 customers, so a longer line is never one); 200 questions on a part of it, open in 24 hours, 102 of them closed; questions on its differing customers in 0 hours; a question 'best new line at a node' in 24 hours (the log does not name that line).
3. Resources: 24 of its 38 customers have a microgrid; 0 of the 0 differing ones; 37 of 37 orders inside the line.
4. Separation: residual part 5 days +1.0, 6 days +1.3, NOORD 5 + 1 +1.3, PROP 5 + 1 +1.6, 20 days +4.3; without meter errors 5 days +0.5, 6 days +0.5, 20 days +1.3, PROP 5 + 1 +0.6.
5. Prices: lines -6.8; width price 0.5 at a node of 3 branches.
6. Tree searches stopped at their limit / all, largest gap: 6 days 7 / 24, 294.2; 20 days 8 / 14, 746.8; NOORD 5 + 1 9 / 32, 807.2; PROP 5 + 1 8 / 37, 276.3.

**F101, scenario 0, true line of 9 customers** (end line; the 5 + 0 tree has no line there)

1. In the candidate pool: 6 + 0 6 days: 0 builders, generated 0, exchanged 0; 20 days: 0 builders, generated 0, exchanged 0; day end no.
2. As a probing question: the line itself in 0 hours (a question adds 2 to 4 customers, so a longer line is never one); 20 questions on a part of it, open in 24 hours, 5 of them closed; questions on its differing customers in 0 hours; a question 'best new line at a node' in 24 hours (the log does not name that line).
3. Resources: 7 of its 9 customers have a microgrid; 0 of the 0 differing ones; 2 of 37 orders inside the line.
4. Separation: residual part 5 days +2.1, 6 days +2.1, NOORD 5 + 1 +2.1, PROP 5 + 1 +2.3, 20 days +3.1; without meter errors 5 days +2.8, 6 days +3.0, 20 days +3.8, PROP 5 + 1 +3.0.
5. Prices: lines -6.8; width price 3.5 at a node of 10 branches.
6. Tree searches stopped at their limit / all, largest gap: 6 days 7 / 24, 294.2; 20 days 8 / 14, 746.8; NOORD 5 + 1 9 / 32, 807.2; PROP 5 + 1 8 / 37, 276.3.

**F34, scenario 0, true line of 51 customers** (junction line; the 5 + 0 tree has a line of 48 customers there)

1. In the candidate pool: 6 + 0 6 days: 0 builders, generated 1, exchanged 0; 20 days: 1 builders, generated 1, exchanged 0; day end no.
2. As a probing question: the line itself in 0 hours (a question adds 2 to 4 customers, so a longer line is never one); 73 questions on a part of it, open in 24 hours, 71 of them closed; questions on its differing customers in 24 hours; a question 'best new line at a node' in 24 hours (the log does not name that line).
3. Resources: 37 of its 51 customers have a microgrid; 3 of the 3 differing ones; 62 of 64 orders inside the line.
4. Separation: residual part 5 days +4.8, 6 days +4.0, NOORD 5 + 1 +4.0, PROP 5 + 1 +6.6, 20 days +31.5; without meter errors 5 days +18.5, 6 days +22.2, 20 days +73.9, PROP 5 + 1 +28.6.
5. Prices: lines -7.3; width price 1.6 at a node of 5 branches.
6. Tree searches stopped at their limit / all, largest gap: 6 days 9 / 37, 145.3; 20 days 6 / 42, 188.0; NOORD 5 + 1 20 / 61, 4174.4; PROP 5 + 1 14 / 66, 449.2.

**F34, scenario 0, true line of 10 customers** (end line; the 5 + 0 tree has no line there)

1. In the candidate pool: 6 + 0 6 days: 0 builders, generated 0, exchanged 0; 20 days: 2 builders, generated 0, exchanged 0; day end no.
2. As a probing question: the line itself in 0 hours (a question adds 2 to 4 customers, so a longer line is never one); 0 questions on a part of it, open in 0 hours, 0 of them closed; questions on its differing customers in 0 hours; a question 'best new line at a node' in 24 hours (the log does not name that line).
3. Resources: 7 of its 10 customers have a microgrid; 0 of the 0 differing ones; 2 of 64 orders inside the line.
4. Separation: residual part 5 days -0.0, 6 days -0.0, NOORD 5 + 1 -0.0, PROP 5 + 1 -0.0, 20 days +0.1; without meter errors 5 days +0.0, 6 days +0.0, 20 days +0.2, PROP 5 + 1 +0.0.
5. Prices: lines -7.3; width price 3.8 at a node of 11 branches.
6. Tree searches stopped at their limit / all, largest gap: 6 days 9 / 37, 145.3; 20 days 6 / 42, 188.0; NOORD 5 + 1 20 / 61, 4174.4; PROP 5 + 1 14 / 66, 449.2.

**F397, scenario 0, true line of 47 customers** (junction line; the 5 + 0 tree has a line of 26 customers there)

1. In the candidate pool: 6 + 0 6 days: 0 builders, generated 0, exchanged 0; 20 days: 0 builders, generated 0, exchanged 0; day end no.
2. As a probing question: the line itself in 0 hours (a question adds 2 to 4 customers, so a longer line is never one); 25 questions on a part of it, open in 24 hours, 20 of them closed; questions on its differing customers in 24 hours; a question 'best new line at a node' in 24 hours (the log does not name that line).
3. Resources: 36 of its 47 customers have a microgrid; 19 of the 23 differing ones; 52 of 52 orders inside the line.
4. Separation: residual part 5 days -19.0, 6 days -11.5, NOORD 5 + 1 -11.5, PROP 5 + 1 +0.6, 20 days +101.5; without meter errors 5 days +17.5, 6 days +21.2, 20 days +93.4, PROP 5 + 1 +27.7.
5. Prices: lines -7.5; width price 20.4 at a node of 59 branches.
6. Tree searches stopped at their limit / all, largest gap: 6 days 8 / 12, 1786.0; 20 days 18 / 29, 1751.2; NOORD 5 + 1 19 / 30, 1786.0; PROP 5 + 1 24 / 44, 1399.5.

**F397, scenario 0, true line of 11 customers** (end line; the 5 + 0 tree has a line of 26 customers there)

1. In the candidate pool: 6 + 0 6 days: 0 builders, generated 0, exchanged 0; 20 days: 0 builders, generated 0, exchanged 0; day end no.
2. As a probing question: the line itself in 0 hours (a question adds 2 to 4 customers, so a longer line is never one); 0 questions on a part of it, open in 0 hours, 0 of them closed; questions on its differing customers in 24 hours; a question 'best new line at a node' in 24 hours (the log does not name that line).
3. Resources: 7 of its 11 customers have a microgrid; 18 of the 23 differing ones; 7 of 52 orders inside the line.
4. Separation: residual part 5 days -19.0, 6 days -11.5, NOORD 5 + 1 -11.5, PROP 5 + 1 +0.6, 20 days +101.5; without meter errors 5 days +17.5, 6 days +21.2, 20 days +93.4, PROP 5 + 1 +27.7.
5. Prices: lines -7.5; width price 20.4 at a node of 59 branches.
6. Tree searches stopped at their limit / all, largest gap: 6 days 8 / 12, 1786.0; 20 days 18 / 29, 1751.2; NOORD 5 + 1 19 / 30, 1786.0; PROP 5 + 1 24 / 44, 1399.5.

**F95, scenario 0, true line of 45 customers** (junction line; the 5 + 0 tree has a line of 43 customers there)

1. In the candidate pool: 6 + 0 6 days: 0 builders, generated 1, exchanged 0; 20 days: 1 builders, generated 1, exchanged 0; day end yes.
2. As a probing question: the line itself in 0 hours (a question adds 2 to 4 customers, so a longer line is never one); 65 questions on a part of it, open in 24 hours, 48 of them closed; questions on its differing customers in 20 hours; a question 'best new line at a node' in 24 hours (the log does not name that line).
3. Resources: 28 of its 45 customers have a microgrid; 1 of the 2 differing ones; 38 of 39 orders inside the line.
4. Separation: residual part 5 days -3.7, 6 days +5.2, NOORD 5 + 1 +5.2, PROP 5 + 1 +16.3, 20 days +33.4; without meter errors 5 days +9.8, 6 days +12.1, 20 days +47.7, PROP 5 + 1 +18.3.
5. Prices: lines -7.7; width price 1.2 at a node of 4 branches.
6. Tree searches stopped at their limit / all, largest gap: 6 days 15 / 25, 1663.4; 20 days 9 / 29, 1189.9; NOORD 5 + 1 26 / 41, 1663.4; PROP 5 + 1 26 / 43, 1794.6.

**F95, scenario 0, true line of 12 customers** (end line; the 5 + 0 tree has a line of 28 customers there)

1. In the candidate pool: 6 + 0 6 days: 0 builders, generated 0, exchanged 0; 20 days: 0 builders, generated 0, exchanged 0; day end no.
2. As a probing question: the line itself in 0 hours (a question adds 2 to 4 customers, so a longer line is never one); 1 questions on a part of it, open in 7 hours, 1 of them closed; questions on its differing customers in 24 hours; a question 'best new line at a node' in 24 hours (the log does not name that line).
3. Resources: 8 of its 12 customers have a microgrid; 11 of the 18 differing ones; 8 of 39 orders inside the line.
4. Separation: residual part 5 days +16.4, 6 days +17.9, NOORD 5 + 1 +17.9, PROP 5 + 1 +31.7, 20 days +48.5; without meter errors 5 days +15.7, 6 days +18.3, 20 days +64.1, PROP 5 + 1 +31.7.
5. Prices: lines -15.4; width price 10.4 at a node of 30 branches.
6. Tree searches stopped at their limit / all, largest gap: 6 days 15 / 25, 1663.4; 20 days 9 / 29, 1189.9; NOORD 5 + 1 26 / 41, 1663.4; PROP 5 + 1 26 / 43, 1794.6.

