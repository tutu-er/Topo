# PROP's Algorithms 1 and 2: where each line is in the code

Line numbers are those of `algorithms.tex`, counted without end lines. The code is `prop/`, a copy of the production package
`ptid/prop`. `ptid/tests/test_standalone.py` checks that every function named here exists and that every constant has the
value given.

## Algorithm 1

| line | step | code |
| ---: | --- | --- |
| 1 | Gate: the unmetered power u and the 1% rule | `identification/model.py`: `model_of`, `balance`, `load_share` |
| 2 | The model and the score H with the P2 line price | `identification/model.py`: `Model`, `saturated_sigma2`, `information_ratio`, `score` |
| 3 | The nine builders' trees and the votes | `identification/builders.py`: `builder_trees` |
| 4 | The pool: lines with at least 3 votes; with the load, each with and without it | `identification/algorithm1.py`: `first_tree`; `identification/load.py`: `with_load` |
| 5 | Local search from the empty tree and each builder tree | `identification/tree_search.py`: `solve`, `local_search` |
| 6 | The tree MIQP over the pool from it, the better kept | `identification/tree_search.py`: `tree_miqp` |
| 7, 8 | At most R = 8 passes; T_k, the pass's starting tree | `identification/algorithm1.py`: `search` |
| 9 | Line generation without a price: the best union of all nodes | `identification/node_search.py`: `best_new_line`, `node_miqp` |
| 10 | Add it, at most 10 per pass, with its parent's width at generation | `identification/algorithm1.py`: `generate`, `children_at` |
| 11 | The Re-selection: the new lines pay the node price, kept only below H(T_k) | `identification/algorithm1.py`: `reselect`, `node_price` |
| 12 | Swaps (at most 3 sweeps) | `identification/node_search.py`: `swap_lines` |
| 13 | The polish inside the loop | `identification/moves.py`: `polish` |
| 14 | A pass that changes nothing ends the loop | `identification/algorithm1.py`: `search` |
| 15 | The certificate of every junction (cabinet) line | `evaluation/certificates.py`: `eligible`, `certificates`, `certify`; `identification/line_test.py`: `line_test` |
| 16 | With the load: its place, decided by its moves | `identification/load.py`: `place` |
| 17 | The result | `identification/algorithm1.py`: `identify`; the certificates and the place join it in `run.py`: `evaluated` |

## Algorithm 2 (one probing day, ended by DUAL)

| line | step | code |
| ---: | --- | --- |
| 1 | Ask from T_0; the leader is T | `probing/algorithm2.py`: `probe_day`, `Standing`; `probing/questions.py`: `ask`, `edits` |
| 2 | Each hour of the day | `probing/algorithm2.py`: `probe_day` |
| 3, 4 | Refit every tree; the leader changes only by m | `probing/algorithm2.py`: `Standing.update` |
| 5, 6 | The old leader joins the candidates of later rebuilds; Ask from the new leader; the evidence sums restart | `probing/algorithm2.py`: `Standing.ask` |
| 7 | The evidence sums: realised and predicted gap changes | `probing/algorithm2.py`: `Standing.update` |
| 8 | kappa | `probing/weights.py`: `kappa` |
| 9, 10 | Each rival's target and shortfall; the open rivals | `probing/questions.py`: `target`; `probing/algorithm2.py`: `Standing.update` |
| 11, 12 | The hour's order | `probing/algorithm2.py`: `buy`; `probing/weights.py`: `weights`, `trusted`; `probing/orders.py`: `menu`, `best_order`, `order_miqp`, `cap_kw` |
| 13 | Delivery; the hour's readings join the data | `resources/participants.py`: `participants`; `resources/simulator.py`: `join` |
| 14 | The day's leader on all data | `probing/algorithm2.py`: `probe_day` |
| 15 | DUAL: Algorithm 1's first tree on all data | `probing/day_end.py`: `dual`; `identification/algorithm1.py`: `first_tree` |
| 16 | The leader on the model's leaves | `identification/sets.py`: `on_leaves` |
| 17 | Algorithm 1's loop from each | `identification/algorithm1.py`: `search` |
| 18 | The lower H; a tie within 1e-9 keeps T_N | `probing/day_end.py`: `choose` |

The spending rules (`baselines/spending.py`: `Spending`) replace line 12 only; NOORD leaves lines 11 and 12 out. Everything
else, DUAL included, is the same code for every method.

## Constants (`config.py`, which explains each)

| constant | value |
| --- | --- |
| `GATE` | 0.01 |
| `FIRST_VOTES` | 3 |
| `FIRST_SECONDS` | 3600.0 |
| `MAX_PASSES` | 8 |
| `ENUMERATE_UP_TO` | 9 |
| `NODE_SECONDS` | 3600.0 |
| `MAX_NEW_LINES` | 10 |
| `RESELECT_SECONDS` | 60.0 |
| `NODE_GAMMA` | 0.5 |
| `PRICED_FROM` | 3 |
| `SWAP_SWEEPS` | 3 |
| `NEW_LINE_CHILDREN` | 5 |
| `TEST_SECONDS` | 60.0 |
| `TREE_GAP` | 0.0001 |
| `VALUE_CNY` | 20000.0 |
| `CAP_KW_PER_CUSTOMER` | 0.2 |
| `HOURLY_BUDGET_CNY` | inf |
| `DAILY_BUDGET_CNY` | inf |
| `ORDER_SECONDS` | 20.0 |
| `ORDER_GAP` | 0.01 |
| `MAX_RESPONSE_PU` | 0.1 |
| `KAPPA_MOST` | 2.0 |
| `KAPPA_RIVAL` | 0.5 |
| `OFFER_SIZES` | 4 |
| `MIN_OFFER_KW` | 0.01 |
| `M` | 4.6 |
| `PLACE_MARGIN` | 8.512023005428146 |
| `POLISH_MARGIN` | 0.001 |
| `DUAL_TIE` | 1e-09 |
