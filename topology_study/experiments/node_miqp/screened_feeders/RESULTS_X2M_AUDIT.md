# The assumed resources at load x 2, before any identification run

Written by `sf_resources.py`. 2 feeders, four fixed scenarios each (physical draws 0, 1, 0, 1; resource configurations 0, 0, 1, 1). M-Adaptive is a scenario assumption, not a survey of installed equipment.

## Who and how large

Smallest / median / largest participant, mean of the four scenarios.

| feeder | customers | participants, by scenario | scale s | PV, kWp | battery, kW | battery, kWh | all PV, kWp | all batteries, kW / kWh | PV below one panel (0.4 kWp) | batteries below 1 kWh |
|---|---:|---|---|---|---|---|---:|---|---|---|
| F101 | 39 | 25 / 21 / 16 / 26 | 0.26 / 0.81 / 1 | 0.67 / 2.3 / 3.9 | 0.97 / 3.4 / 5.7 | 3.9 / 14 / 23 | 49 | 73 / 293 | 0 / 0 / 0 / 0 | 0 / 0 / 0 / 0 |
| F34 | 61 | 44 / 40 / 50 / 35 | 0.26 / 1 / 1 | 0.72 / 2.4 / 3.9 | 1.1 / 3.7 / 5.9 | 4.4 / 15 / 24 | 101 | 154 / 615 | 0 / 0 / 0 / 0 | 0 / 0 / 0 / 0 |

## Against demand, 20 passive days

PV / demand, battery / day and battery / peak: smallest / median / largest participant. Near zero: quarter-hours with less than 0.05 kW at a participant's meter, without and with the resources. Hourly step: standard deviation of the change from one hour to the next.

| feeder | PV energy / feeder demand | PV / own demand | battery kWh / own day | battery kW / own peak hour | near zero, without -> with | sending power out | feeder sending out | hourly step, kW, without -> with | charge: 25% / median / 75% | empty / full |
|---|---:|---|---|---|---|---:|---:|---|---|---|
| F101 | 27% | 0.18 / 0.62 / 1.1 | 0.35 / 1.1 / 2 | 0.29 / 0.91 / 2 | 6% -> 61% | 2% | 0% | 0.80 -> 0.68 | 0% / 11% / 37% | 42% / 2% |
| F34 | 28% | 0.097 / 0.65 / 1.2 | 0.17 / 1.1 / 1.9 | 0.2 / 0.85 / 3.6 | 4% -> 63% | 1% | 0% | 1.06 -> 0.94 | 0% / 7% / 35% | 40% / 2% |
| *main M sets, 8 days* | 36% | 0.77 (median) | 1.3 (median) | 1.1 (median) | 2% -> 68% | 4% | 1% | 0.95 -> 0.77 | 3% / 28% / 64% | 30% / 6% |

## Flexibility on day 6 against the hour's cap

Sum over the participants of the largest change each can hold for the hour. By scenario where separated by /; hours: smallest and mean of the 24.

| feeder | cap, kW | up (more consumption): smallest, mean hour | down: smallest, mean hour | hours with less than the cap, up / down | customers with an offer: smallest, mean hour |
|---|---:|---|---|---|---|
| F101 | 7.3 | 65, 78 / 54, 65 / 47, 53 / 69, 80 | 5, 14 / 11, 26 / 17, 29 / 3, 27 | 0 / 0 / 0 / 0 ; 2 / 0 / 0 / 4 | 25, 25 / 20, 21 / 16, 16 / 25, 26 |
| F34 | 15.0 | 133, 155 / 129, 138 / 157, 176 / 99, 110 | 51, 80 / 23, 66 / 15, 69 / 13, 53 | 0 / 0 / 0 / 0 ; 0 / 0 / 1 / 1 | 44, 44 / 39, 40 / 49, 50 / 35, 35 |

## Where: participants behind every true line (offline)

Customers @ participants by scenario; in brackets the participants among the customers of the line that no smaller line holds.

| feeder | lines | lines without any participant |
|---|---|---:|
| F101 | 9 @ 7/6/1/5 (7/6/1/5); 10 @ 4/3/5/6 (4/3/5/6); 19 @ 13/11/10/14 (13/11/10/14); 19 @ 11/9/6/11 (0/0/0/0); 38 @ 24/20/16/25 (0/0/0/0) | 0 |
| F34 | 10 @ 7/5/6/6 (7/5/6/6); 11 @ 9/8/9/7 (9/8/9/7); 12 @ 7/10/11/6 (7/10/11/6); 12 @ 8/7/9/7 (8/7/9/7); 28 @ 21/17/24/16 (13/10/15/9); 40 @ 28/27/35/22 (0/0/0/0); 51 @ 37/35/44/29 (0/0/0/0) | 0 |

## Limits

| feeder | largest hourly demand of a customer, kW | largest quarter-hour import at a meter with resources, kW | participants on three phases | quarter-hours above 14.5 kW at participants: demand alone / net |
|---|---:|---:|---|---|
| F101 | 22.6 | 23.5 | 3 / 3 / 1 / 4 | 0 / 80 / 0 / 80 ; 0 / 80 / 0 / 80 |
| F34 | 25.7 | 27.5 | 6 / 4 / 8 / 3 | 0 / 222 / 226 / 0 ; 0 / 213 / 221 / 0 |
