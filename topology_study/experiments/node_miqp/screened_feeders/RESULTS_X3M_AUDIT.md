# The assumed resources at load x 3, before any identification run

Written by `sf_resources.py`. 3 feeders, four fixed scenarios each (physical draws 0, 1, 0, 1; resource configurations 0, 0, 1, 1). M-Adaptive is a scenario assumption, not a survey of installed equipment.

## Who and how large

Smallest / median / largest participant, mean of the four scenarios.

| feeder | customers | participants, by scenario | scale s | PV, kWp | battery, kW | battery, kWh | all PV, kWp | all batteries, kW / kWh | PV below one panel (0.4 kWp) | batteries below 1 kWh |
|---|---:|---|---|---|---|---|---:|---|---|---|
| F101 | 39 | 25 / 21 / 16 / 26 | 0.38 / 1 / 1 | 1 / 2.7 / 3.9 | 1.5 / 3.9 / 5.9 | 5.8 / 16 / 23 | 58 | 85 / 342 | 0 / 0 / 0 / 0 | 0 / 0 / 0 / 0 |
| F34 | 61 | 44 / 40 / 50 / 35 | 0.39 / 1 / 1 | 1.1 / 2.7 / 3.9 | 1.7 / 4.1 / 5.9 | 6.6 / 16 / 24 | 113 | 172 / 686 | 0 / 0 / 0 / 0 | 0 / 0 / 0 / 0 |
| F95 | 61 | 38 / 41 / 37 / 31 | 0.27 / 1 / 1 | 0.79 / 2.6 / 3.9 | 1 / 4 / 5.9 | 4.2 / 16 / 24 | 97 | 143 / 570 | 0 / 0 / 0 / 0 | 0 / 0 / 0 / 0 |

## Against demand, 20 passive days

PV / demand, battery / day and battery / peak: smallest / median / largest participant. Near zero: quarter-hours with less than 0.05 kW at a participant's meter, without and with the resources. Hourly step: standard deviation of the change from one hour to the next.

| feeder | PV energy / feeder demand | PV / own demand | battery kWh / own day | battery kW / own peak hour | near zero, without -> with | sending power out | feeder sending out | hourly step, kW, without -> with | charge: 25% / median / 75% | empty / full |
|---|---:|---|---|---|---|---:|---:|---|---|---|
| F101 | 21% | 0.12 / 0.52 / 1.1 | 0.24 / 0.93 / 2 | 0.21 / 0.73 / 1.7 | 3% -> 54% | 1% | 0% | 1.20 -> 1.09 | 0% / 6% / 33% | 49% / 2% |
| F34 | 21% | 0.065 / 0.49 / 1.2 | 0.11 / 0.84 / 1.9 | 0.17 / 0.64 / 3.2 | 2% -> 53% | 1% | 0% | 1.57 -> 1.45 | 0% / 2% / 27% | 49% / 1% |
| F95 | 28% | 0.073 / 0.7 / 1.3 | 0.14 / 1 / 1.9 | 0.17 / 0.8 / 1.7 | 1% -> 61% | 2% | 0% | 0.94 -> 0.80 | 0% / 10% / 45% | 39% / 3% |
| *main M sets, 8 days* | 36% | 0.77 (median) | 1.3 (median) | 1.1 (median) | 2% -> 68% | 4% | 1% | 0.95 -> 0.77 | 3% / 28% / 64% | 30% / 6% |

## Flexibility on day 6 against the hour's cap

Sum over the participants of the largest change each can hold for the hour. By scenario where separated by /; hours: smallest and mean of the 24.

| feeder | cap, kW | up (more consumption): smallest, mean hour | down: smallest, mean hour | hours with less than the cap, up / down | customers with an offer: smallest, mean hour |
|---|---:|---|---|---|---|
| F101 | 11.0 | 76, 89 / 67, 78 / 56, 63 / 83, 94 | 8, 16 / 15, 31 / 22, 33 / 3, 28 | 0 / 0 / 0 / 0 ; 3 / 0 / 0 / 10 | 25, 25 / 20, 21 / 16, 16 / 25, 26 |
| F34 | 22.2 | 153, 173 / 146, 156 / 179, 196 / 113, 124 | 38, 68 / 22, 60 / 15, 63 / 14, 49 | 0 / 0 / 0 / 0 ; 0 / 1 / 7 / 10 | 43, 44 / 39, 40 / 49, 50 / 35, 35 |
| F95 | 14.4 | 105, 129 / 137, 151 / 70, 114 / 98, 113 | 32, 64 / 18, 56 / 78, 97 / 25, 39 | 0 / 0 / 0 / 0 ; 0 / 0 / 0 / 0 | 38, 38 / 41, 41 / 37, 37 / 31, 31 |

## Where: participants behind every true line (offline)

Customers @ participants by scenario; in brackets the participants among the customers of the line that no smaller line holds.

| feeder | lines | lines without any participant |
|---|---|---:|
| F101 | 9 @ 7/6/1/5 (7/6/1/5); 10 @ 4/3/5/6 (4/3/5/6); 19 @ 13/11/10/14 (13/11/10/14); 19 @ 11/9/6/11 (0/0/0/0); 38 @ 24/20/16/25 (0/0/0/0) | 0 |
| F34 | 10 @ 7/5/6/6 (7/5/6/6); 11 @ 9/8/9/7 (9/8/9/7); 12 @ 7/10/11/6 (7/10/11/6); 12 @ 8/7/9/7 (8/7/9/7); 28 @ 21/17/24/16 (13/10/15/9); 40 @ 28/27/35/22 (0/0/0/0); 51 @ 37/35/44/29 (0/0/0/0) | 0 |
| F95 | 12 @ 8/11/7/4 (8/11/7/4); 16 @ 10/10/10/10 (10/10/10/10); 16 @ 10/10/8/6 (10/10/8/6); 17 @ 10/10/12/11 (10/10/12/11); 29 @ 18/21/19/15 (0/0/0/0); 45 @ 28/31/27/21 (0/0/0/0) | 0 |

## Limits

| feeder | largest hourly demand of a customer, kW | largest quarter-hour import at a meter with resources, kW | participants on three phases | quarter-hours above 14.5 kW at participants: demand alone / net |
|---|---:|---:|---|---|
| F101 | 33.9 | 35.4 | 3 / 3 / 1 / 4 | 0 / 86 / 0 / 86 ; 0 / 86 / 0 / 86 |
| F34 | 38.5 | 41.2 | 6 / 4 / 8 / 3 | 58 / 570 / 566 / 0 ; 54 / 541 / 559 / 0 |
| F95 | 25.3 | 26.1 | 6 / 5 / 4 / 6 | 111 / 110 / 72 / 37 ; 89 / 88 / 66 / 25 |
