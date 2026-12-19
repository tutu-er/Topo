# What make_topo.py folded (generated)

PROP's values folded into the study's text (make_topo.py step 2), in the definitions topo/ keeps, in the order they were applied. Definitions that only a dropped branch used are left out of topo/ afterwards.

| module | definition | fold |
| --- | --- | --- |
| method/identify.py | passes | `if 'st.pair_swap': dropped` |
| method/identify.py | passes | `test 'st.until_stable and set(canonical(tree)) == round_start' -> 'set(canonical(tree)) == round_start'` |
| method/identify.py | passes | `if 'st.loop_prune': its elif kept` |
| method/identify.py | passes | `if 'st.node_swap': kept` |
| method/identify.py | first_tree | `if 'st.first_votes > 1': kept` |
| method/identify.py | identify | `if 'st.evidence': dropped` |
| method/identify.py | identify | `if 'st.labels or st.first_extra > 0. or paired_first is not None': dropped` |
| method/identify.py | identify | `if 'not st.select_loop': dropped` |
| method/identify.py | price_select | `if 'added or st.reselect_every': kept` |
| method/identify.py | price_select | `'st.select_price == "gen"' ? -> 'c_start'` |
| method/identify.py | price_select | `'st.select_price == "gen"' ? -> 'c_gen'` |
| method/identify.py | price_select | `'st.node_price_from' ? -> '(lambda c: c >= st.node_price_from)'` |
| method/identify.py | price_select | `if 'not (st.select_loop and st.select and st.node_refinement)': dropped` |
| method/identify.py | price | `if '(added or st.reselect_every) and st.select': kept` |
| method/identify.py | price | `if 'not st.node_refinement': dropped` |
| method/identify.py | price | `if 'st.select_price': kept` |
| method/identify.py | solve | `'st.tighten' ? -> 'value'` |
| method/identify.py | passes | `if 'st.loop_polish': kept` |
| method/identify.py | price | `unreachable after the return of line 246: 10 statements dropped` |
| method/model.py | Model | `'PENALTY == "orig"' ? -> '2*self.beta/self.N'` |
| method/model.py | Model | `PENALTY -> 'p2'` |
| method/model.py | Model | `if 'PENALTY == "p2"': kept` |
| method/model.py | Model | `PENALTY -> 'p2'` |
| method/model.py | Model | `P_S -> 2` |
| method/model.py | Model | `test 'P_S is not None and p_s is None' -> 'p_s is None'` |
| method/model.py | line_price | `if 'kind == "bic"': dropped` |
| method/model.py | line_price | `if 'kind == "orig"': dropped` |
| method/model.py | (module) | `PENALTY -> 'p2'` |
| method/model.py | (module) | `PENALTY -> 'p2'` |
| method/search.py | node_swap | `if 'len(kids) > max_children and wide_greedy': its elif kept` |
| method/search.py | best_addition | `if 'node_pairs': dropped` |
| method/search.py | best_addition | `if 'node_warm': kept` |
| method/search.py | best_addition | `if 'not wide_node_miqp': dropped` |
| method/search.py | best_addition | `if 'len(kids) > max_children and wide_greedy': dropped` |
| method/search.py | node_swap | `if 'len(kids) > max_children and not wide_node_miqp': its elif kept` |
| runs/households.py | world | `WORLD -> 'battery'` |
| runs/households.py | order_tan | `test 'WORLD == "flat" or flat_only(f)' -> 'flat_only(f)'` |
| runs/node_probe2.py | refit | `if 'KEEP_BETTER and prev is not None and laminar(prev)': dropped` |
| runs/node_probe2.py | refit | `'DECIDED and ST.decided_step' ? -> '(tree, [])'` |
| runs/node_probe2.py | refit | `if 'PRUNE_DAYS and ST.end_prune': dropped` |
| runs/node_probe2.py | refit | `if 'ST.loop_polish': kept` |
| runs/node_probe2.py | off_root | `'on' ? -> 'dict(root_swap=False)'` |
| runs/node_probe2.py | end_margin | `'st.end_polish' ? -> 'math.inf'` |
| runs/node_probe2.py | finish | `if 'not root_swap': kept` |
| runs/node_probe2.py | finish | `unreachable after the return of line 349: 10 statements dropped` |
| runs/probe_cert.py | battery_days | `households.WORLD -> 'battery'` |
| runs/probe_cert.py | run_switches | `'FREEZE_QUESTIONS' ? -> '{}'` |
| runs/probe_cert.py | run_switches | `'households.WORLD == "battery"' ? -> '{"battery_world": households.battery_wor'` |
| runs/probe_cert.py | run_switches | `households.WORLD -> 'battery'` |
| runs/probe_cert.py | run_switches | `ATTACH -> True` |
| runs/probe_cert.py | run_switches | `model_module.P_S -> 2` |
| runs/probe_cert.py | run_switches | `DEVICES -> 0` |
| runs/probe_cert.py | run_switches | `HALF_GAP -> True` |
| runs/probe_cert.py | run_switches | `PHI -> True` |
| runs/probe_cert.py | run_switches | `KAPPA_HALF -> True` |
| runs/probe_cert.py | run_switches | `KAPPA -> 'usefulness'` |
| runs/probe_cert.py | run_switches | `PI -> 'decided'` |
| runs/probe_cert.py | run_switches | `A_R -> 'one'` |
| runs/probe_cert.py | run_switches | `WEIGHTS -> 'accuracy'` |
| runs/probe_cert.py | run_switches | `STAKES -> True` |
| runs/probe_cert.py | run_switches | `END_CLIMB -> True` |
| runs/probe_cert.py | run_switches | `NEW_LINES -> True` |
| runs/probe_cert.py | run_switches | `STEADY -> True` |
| runs/probe_cert.py | probe_day | `if 'RANDOM is not None and RANDOM.get("rule") is not None': dropped` |
| runs/probe_cert.py | probe_day | `'ATTACH' ? -> '[list(L) for L in attached]'` |
| runs/probe_cert.py | probe_day | `if 'RANDOM is not None and "baseline" in entry': dropped` |
| runs/probe_cert.py | probe_day | `if 'RANDOM is not None': its elif kept` |
| runs/probe_cert.py | probe_day | `if 'AIM_LOG': dropped` |
| runs/probe_cert.py | probe_day | `'KAPPA_HALF' ? -> '.5'` |
| runs/probe_cert.py | probe_day | `if 'AIM_LOG': dropped` |
| runs/probe_cert.py | probe_day | `SWITCH_CLIMB -> False` |
| runs/probe_cert.py | probe_day | `'not FREEZE_QUESTIONS and lead != "T" and H["T"]-H[lead] >= (SWITCH_MARGIN if STEADY else 0.)' -> 'lead != "T" and H["T"]-H[lead] >= (SWITCH_MARGIN if STEADY else 0.)'` |
| runs/probe_cert.py | probe_day | `if 'RANDOM is not None': dropped` |
| runs/probe_cert.py | probe_day | `if 'DEVICES': dropped` |
| runs/probe_cert.py | probe_day | `if 'AIM_LOG': dropped` |
| runs/probe_cert.py | probe_day | `START_CLIMB -> False` |
| runs/probe_cert.py | ask | `'ATTACH' ? -> 'attached'` |
| runs/probe_cert.py | ask | `'climb_it' ? -> 'built(model, tree, seconds, up)'` |
| runs/probe_cert.py | kappa_of | `if 'KAPPA == "leader"': dropped` |
| runs/probe_cert.py | question_weights | `if 'HALF_GAP': kept` |
| runs/probe_cert.py | question_weights | `if 'WEIGHTS == "context"': dropped` |
| runs/probe_cert.py | question_weights | `if 'WEIGHTS == "stakes"': dropped` |
| runs/probe_cert.py | probing_settles | `test 'reach is None or not PHI or PI != "decided"' -> 'reach is None'` |
| runs/probe_cert.py | odds | `if 'PI == "week"': else kept` |
| runs/probe_cert.py | questions | `if 'NEW_LINES': kept` |
| runs/probe_cert.py | questions | `test 'ADDITIONS and up is not None' -> 'up is not None'` |
| runs/probe_cert.py | probe_day | `if 'AIM_LOG and not PHI and STAKES and WEIGHTS == "accuracy" and PI == "decided"': dropped` |
| runs/probe_cert.py | probe_day | `'STAKES' ? -> 'question_weights(trees, lead, H, delta, '` |
| runs/probe_cert.py | probe_day | `if 'STAKES and PHI and WEIGHTS == "accuracy" and PI == "decided" and not HALF_GAP': else kept` |
| runs/probe_cert.py | probe_day | `'STEADY' ? -> 'SWITCH_MARGIN'` |
