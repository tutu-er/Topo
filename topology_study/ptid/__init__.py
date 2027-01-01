"""ptid: partial topology identification and cost-aware probing for low-voltage feeders.

    prop/     PROP, the adopted method: the production code. Start here.
    tests/    checks of the code; test_prop_package.py and test_standalone.py are the production code's

The rest is the study's history. It is kept because the stored rows were made by it and are replayed with it; the production
code imports none of it, apart from two adapters that say so. Do not add to it:
    method/   the earlier Algorithm 1 and Algorithm 2 with every arm, switch and ablation (PROP is its arm WGT)
    cases/    reading the study's cases: the development library, the real EU LV feeders, a simulated probing day
    runs/     the cases, the probing days and the diagnostics of the stored runs

Only numpy, scipy and gurobipy are needed. See README.md one level up.
"""
