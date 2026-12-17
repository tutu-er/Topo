# What make_kernel.py folded (generated)

The values of the KERNEL profile's SWITCHES and SETTINGS (gen/profiles.py) folded into the study's text, in the definitions kernel/ keeps, in the order they were applied. The fold runs on the seamed text (SEAMS.md: rename, FIXES, SEAMS, then the fold), so it also folds seamed text (refit's `st.<setting>` tests). Definitions that only a dropped branch used are left out of kernel/ afterwards.

| module | definition | fold |
| --- | --- | --- |
| method/identify.py | passes | `if 'st.pair_swap': dropped` |
| method/identify.py | passes | `test 'st.until_stable and set(canonical(tree)) == round_start' -> 'set(canonical(tree)) == round_start'` |
| method/identify.py | passes | `if 'st.loop_prune': its elif kept` |
| method/identify.py | passes | `if 'st.node_swap': kept` |
| method/identify.py | identify | `if 'st.evidence': dropped` |
| method/identify.py | identify | `test 'st.labels or st.first_extra > 0. or paired_first is not None' -> 'st.first_extra > 0. or paired_first is not None'` |
| method/identify.py | identify | `if 'not st.select_loop': dropped` |
| method/identify.py | price | `test '(added or st.reselect_every) and st.select' -> 'added or st.reselect_every'` |
| method/identify.py | price | `if 'not st.node_refinement': dropped` |
| method/identify.py | solve | `'st.tighten' ? -> 'value'` |
| method/model.py | Model | `P_S -> 2` |
| method/model.py | Model | `test 'P_S is not None and p_s is None' -> 'p_s is None'` |
| runs/households.py | world | `WORLD -> 'menus'` |
| runs/households.py | order_tan | `test 'WORLD == "flat" or flat_only(f)' -> 'flat_only(f)'` |
| runs/households.py | rating | `test 'WORLD == "flat" or flat_only(f)' -> 'flat_only(f)'` |
| runs/node_probe2.py | refit | `'st.prev_margin' ? -> '0.'` |
| runs/node_probe2.py | refit | `'DECIDED and st.decided_step' ? -> '(old, [])'` |
| runs/node_probe2.py | refit | `if 'PRUNE_DAYS and st.prev_prune': dropped` |
| runs/node_probe2.py | refit | `test 'KEEP_BETTER and prev is not None and laminar(prev)' -> 'prev is not None and laminar(prev)'` |
| runs/node_probe2.py | refit | `'DECIDED and st.decided_step' ? -> '(tree, [])'` |
| runs/node_probe2.py | refit | `if 'PRUNE_DAYS and st.end_prune': dropped` |
| runs/probe_cert.py | day_end | `if 'END_CLIMB': kept` |
| runs/probe_cert.py | probe_day | `'ATTACH' ? -> '[]'` |
| runs/probe_cert.py | probe_day | `if 'RANDOM is not None': its elif kept` |
| runs/probe_cert.py | probe_day | `if 'AIM_LOG': dropped` |
| runs/probe_cert.py | probe_day | `'KAPPA_HALF' ? -> '.5'` |
| runs/probe_cert.py | probe_day | `if 'AIM_LOG': dropped` |
| runs/probe_cert.py | probe_day | `'STEADY' ? -> 'SWITCH_MARGIN'` |
| runs/probe_cert.py | probe_day | `if 'DEVICES': dropped` |
| runs/probe_cert.py | probe_day | `if 'AIM_LOG': dropped` |
| runs/probe_cert.py | ask | `'ATTACH' ? -> '()'` |
| runs/probe_cert.py | climb | `'STEADY' ? -> 'SWITCH_MARGIN'` |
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
