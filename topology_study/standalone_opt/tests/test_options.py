"""The options (DESIGN.md section 10, test_options.py): enums, the development hook, presets, keys and digests,
effective options and the registered rows. No solver; the kernel is imported through opt.core."""
from __future__ import annotations

from dataclasses import asdict, fields, replace

import pytest

from gen import profiles
from opt import core, options
from opt.options import PRESETS, Options

POINTS = ("8+0", "6+0", "5+0", "5+1")


@pytest.mark.parametrize("field,value", [("node_price", "wide2"), ("reselect", "always"), ("polish", "end"),
                                         ("day_end", "after"), ("climb", "D4"), ("penalty", "BIC")])
def test_enums_validated(field, value):
    with pytest.raises(ValueError, match=field):
        Options(**{field: value})


def test_d2_refused():
    with pytest.raises(ValueError, match="never registered"):
        Options(climb="D2")


def test_dev_refused_covers_the_design_list():
    read = set(core.kernel_info()["settings_read"])
    every = {f.name for f in fields(core.Settings)}
    want = set(options.OWNED) | set(options.FOLDED) | {"node_threads", "root_gamma", "lam", "p_s"} | (every-read)
    assert set(options.DEV_REFUSED) == want
    assert {"root_gamma", "lam", "p_s"} <= read                  # read, but they would act on part of a run only
    assert "root_swap" in options.DEV_REFUSED["root_gamma"]
    assert all("constant" in options.DEV_REFUSED[k] and "refit" in options.DEV_REFUSED[k] for k in ("lam", "p_s"))
    assert len(options.FOLDED) == 21 and set(options.OWNED) >= {"K", "node_gamma", "node_price_from"}


@pytest.mark.parametrize("field", sorted(options.DEV_REFUSED))
def test_dev_hook_refuses(field):
    with pytest.raises(ValueError, match="refuses"):
        Options(settings=((field, 1),))


def test_dev_hook_allows_only_live_unowned_fields():
    allowed = {f.name for f in fields(core.Settings)}-set(options.DEV_REFUSED)
    assert allowed == {"gate", "rounds", "large_n", "short_seconds", "long_seconds", "start_seconds", "repairs",
                       "node_seconds", "seed", "swap_passes", "first_votes", "first_seconds", "first_extra"}
    with pytest.raises(ValueError, match="not an identify.Settings field"):
        Options(settings=(("no_such_field", 1),))
    with pytest.raises(ValueError, match="twice"):
        Options(settings=(("rounds", 1), ("rounds", 2)))


def test_cast_by_annotation():
    o = Options(settings=(("rounds", "4"), ("node_seconds", "30"), ("first_extra", "0.5"), ("seed", 3.0)))
    assert dict(o.settings) == dict(rounds=4, node_seconds=30., first_extra=.5, seed=3)
    assert isinstance(dict(o.settings)["node_seconds"], float) and isinstance(dict(o.settings)["rounds"], int)
    assert options.cast("int | None", "none") is None and options.cast("int | None", None) is None
    assert options.cast("int | None", "1") == 1        # p_s's annotation (the hook refuses p_s itself)
    assert options.cast("bool", "true") is True and options.cast("bool", "0") is False and options.cast("bool", 1)
    for bad in [("int", "4.5"), ("int", True), ("float", False), ("bool", "maybe"), ("bool", 2)]:
        with pytest.raises(ValueError):
            options.cast(*bad)
    assert options.settings(o).rounds == 4 and options.settings(o).first_extra == .5


def test_presets_resolve_to_the_table():
    table = {   # DESIGN.md 4.4: node_price, reselect, polish, day_end, climb, penalty
        "OPT": ("general", "every", "loop", "dual", "D3", "p2"),
        "OPT-W0": ("none", "every", "loop", "dual", "D3", "p2"),
        "D": ("wide", "every", "loop", "dual", "D0", "orig"),
        "D3": ("wide", "every", "loop", "dual", "D3", "orig"),
        "P2": ("wide", "every", "loop", "dual", "D0", "p2"),
        "VAL0": ("wide", "conditional", "after", "val0", "D0", "orig"),
    }
    assert set(PRESETS) == set(table)
    for name, want in table.items():
        assert tuple(getattr(PRESETS[name], k) for k in options.NAMES) == want and PRESETS[name].settings == ()
        assert options.name(PRESETS[name]) == name
    assert Options() == PRESETS["OPT"]
    assert options.name(replace(PRESETS["OPT"], climb="D1")) is None


def test_key_and_digest_stable_and_order_independent():
    a = Options(settings=(("rounds", 4), ("seed", 3)))
    b = Options(settings=(("seed", "3"), ("rounds", "4")))
    assert a == b and options.key(a) == options.key(b) and options.digest(a) == options.digest(b)
    assert options.digest(a) != options.digest(PRESETS["OPT"]) and len(options.digest(a)) == 12
    assert options.digest(PRESETS["OPT"]) == options.digest(Options())       # stable across instances
    for o in [*PRESETS.values(), a, Options(settings=(("first_extra", .25), ("gate", .02)))]:
        assert options.from_key(options.key(o)) == o
    assert len({options.digest(o) for o in PRESETS.values()}) == len(PRESETS)


def test_resolve():
    o = options.resolve("D", ["node_price=none"], ["rounds=4"])
    assert o == replace(PRESETS["D"], node_price="none", settings=(("rounds", 4),))
    with pytest.raises(ValueError):
        options.resolve("OPT", ["colour=red"])


def test_effective_drops_climb_and_day_end_at_k0_only():
    o = PRESETS["OPT"]
    for p in ("8+0", "6+0", "5+0", (3, 0)):
        e = options.effective(o, p)
        assert e["climb"] is None and e["day_end"] is None and e["node_price"] == "general"
    for p in ("5+1", "5+2", "1+7"):
        e = options.effective(o, p)
        assert e["climb"] == "D3" and e["day_end"] == "dual"
    for bad in ("0+1", "5+4", "8", (9, 0)):
        with pytest.raises(ValueError):
            options.effective(o, bad)
    assert options.digest(options.effective(PRESETS["D"], "8+0")) == \
        options.digest(options.effective(PRESETS["D3"], "8+0"))
    assert options.digest(options.effective(PRESETS["D"], "5+1")) != \
        options.digest(options.effective(PRESETS["D3"], "5+1"))


def reg(o, p):
    return options.registration(o, p)


def test_registration_opt_and_opt_w0():
    for p in POINTS:
        r = reg(PRESETS["OPT"], p)
        assert r["registered"] and not r["dev"] and r["rev"] == "8190842" and r["machine"] == "server"
        assert all("_OPT_s81" in f or "/opt2_wrong_" in f for f in r["files"]), r["files"]
        r = reg(PRESETS["OPT-W0"], p)
        assert r["registered"] and all("_OPTW0_s81" in f for f in r["files"]), r["files"]
    assert reg(PRESETS["OPT"], "5+0")["reading"] == "exact where proved"
    assert not reg(PRESETS["OPT"], "5+2")["registered"] and not reg(PRESETS["OPT-W0"], "5+2")["registered"]
    v = reg(replace(PRESETS["OPT"], day_end="val0"), "5+1")
    assert v["registered"] and any("whole days[0]" in f for f in v["files"])
    assert reg(replace(PRESETS["OPT"], day_end="val0"), "8+0") == reg(PRESETS["OPT"], "8+0")   # x + 0: no day end


def test_registration_w_pilot_rows_and_digests():
    dn = replace(PRESETS["D"], node_price="none")
    r = reg(dn, "8+0")
    assert r["registered"] and r["files"] == ["~/runs/W/d8_W0_s81.jsonl (16 rows, arms.W0; orig)"]
    assert options.digest(options.effective(dn, "8+0")) != options.digest(options.effective(PRESETS["OPT-W0"], "8+0"))
    assert not reg(dn, "6+0")["registered"]
    assert "d8_W2_s81" in reg(replace(PRESETS["D"], node_price="general"), "8+0")["files"][0]
    assert reg(PRESETS["D3"], "8+0") == reg(PRESETS["D"], "8+0")
    assert reg(PRESETS["P2"], "8+0") != reg(PRESETS["D"], "8+0") and reg(PRESETS["P2"], "8+0")["registered"]
    r = reg(PRESETS["D3"], "5+1")
    assert r["registered"] and r["machine"] == "server" and all("W1_s81" in f or "DD3" in f for f in r["files"])


def test_registration_val0_and_s8():
    for p in POINTS:
        assert reg(PRESETS["VAL0"], p)["registered"]
    for c in ("D3", "D1"):
        r = reg(replace(PRESETS["VAL0"], climb=c), "5+1")
        assert r["registered"] and r["study"] == f"S8 arm {c}" and r["rev"] == "dc8faa7"
    assert not reg(replace(PRESETS["OPT"], climb="D1"), "5+1")["registered"]     # D1 outside the VAL0 preset


def test_never_registered():
    """DESIGN.md 4.6: "Not registered at any point" (x + 0 included, although the day end does not run there)."""
    for name, o in PRESETS.items():
        for p in ("8+0", "6+0", "5+0", "5+1", "5+2", "2+1"):
            s = reg(replace(o, day_end="single"), p)
            assert not s["registered"] and "single" in s["why"], (name, p)
            d = reg(replace(o, settings=(("rounds", 2),)), p)
            assert d == dict(registered=False, study=None, files=[], rev=None, machine=None, reading=None, rows=None,
                             dev=True, why="a development setting")
            if o.day_end != "val0":
                assert not reg(replace(o, polish="after"), p)["registered"]
                assert not reg(replace(o, climb="D1"), p)["registered"]
            if p in ("5+2",) and o.day_end != "val0":
                assert "k >= 2" in reg(o, p)["why"]
    assert reg(PRESETS["VAL0"], "8+0")["registered"] and not reg(replace(PRESETS["VAL0"], day_end="dual"), "8+0")[
        "registered"]                                   # polish after with the dual end, also at x + 0


def test_registered_table_well_formed():
    assert len(options.REGISTERED) >= 25
    for (dg, p), v in options.REGISTERED.items():
        options.xk(p)
        assert len(dg) == 12 and v["files"] and v["reading"] and v["rev"] and v["machine"] in ("server", "PC")


def test_folded_keys_are_the_profiles():
    assert options.FOLDED == tuple(profiles.KERNEL_SETTINGS)
    for o in PRESETS.values():
        for st in (options.settings(o), options.first_settings(o)):
            assert {k: asdict(st)[k] for k in options.FOLDED} == profiles.KERNEL_SETTINGS


D86 = " (wrong-cert output: the d8 and d6 rows)"
X5 = " (wrong-cert output: the x5 rows' VAL0-end trees, not D's)"
VAL0_END = " (wrong-cert output: these rows' VAL0-end trees)"
HOURS = " (days[0], hours only: its end is VAL0's)"
WHOLE = " (the whole days[0] row: hours and VAL0's end)"


def test_registered_files_are_the_pinned_names():
    """Every entry's files, record keys included, against literal names (the queue scripts': phaseOPT.sh and
    phaseOPT2.sh's opt2_<step>.log for OPT, chain_<T>_s81.log for OPT-W0 and W1, phaseS.sh's ~/runs/S2, R and P0,
    DD3/phaseDD3.sh, P2/run_local.sh), and no other entry."""
    P, v0 = PRESETS, lambda o: replace(o, day_end="val0")
    P2 = "experiments/node_miqp/P2/s81/"
    want = [
        (P["OPT"], {
            "8+0": ["~/runs/W/d8_OPT_s81.jsonl (arms.W2)", "~/runs/W/opt2_wrong_d86.log"+D86],
            "6+0": ["~/runs/W/d6_OPT_s81.jsonl (arms.W2)", "~/runs/W/opt2_wrong_d86.log"+D86],
            "5+0": ["~/runs/W/starts_OPT_s81.jsonl (splits['1'].start)"],
            "5+1": ["~/runs/W/starts_OPT_s81.jsonl (start)", "~/runs/W/x5_OPT_s81.jsonl"+HOURS,
                    "~/runs/W/end_OPT_s81.json (D's end)", "~/runs/W/opt2_wrong_x5.log"+X5]}),
        (v0(P["OPT"]), {"5+1": ["~/runs/W/starts_OPT_s81.jsonl (start)", "~/runs/W/x5_OPT_s81.jsonl"+WHOLE,
                                "~/runs/W/opt2_wrong_x5.log"+VAL0_END]}),
        (P["OPT-W0"], {
            "8+0": ["~/runs/W/d8_OPTW0_s81.jsonl (arms.W0)", "~/runs/W/chain_OPTW0_s81.log"+D86],
            "6+0": ["~/runs/W/d6_OPTW0_s81.jsonl (arms.W0)", "~/runs/W/chain_OPTW0_s81.log"+D86],
            "5+0": ["~/runs/W/starts_OPTW0_s81.jsonl (splits['1'].start)"],
            "5+1": ["~/runs/W/starts_OPTW0_s81.jsonl (start)", "~/runs/W/x5_OPTW0_s81.jsonl"+HOURS,
                    "~/runs/W/end_OPTW0_s81.json (D's end)", "~/runs/W/chain_OPTW0_s81.log"+X5]}),
        (v0(P["OPT-W0"]), {"5+1": ["~/runs/W/starts_OPTW0_s81.jsonl (start)", "~/runs/W/x5_OPTW0_s81.jsonl"+WHOLE,
                                   "~/runs/W/chain_OPTW0_s81.log"+VAL0_END]}),
        (P["D"], {
            "8+0": ["~/runs/W/d8_W1_s81.jsonl (arms.W1)", "~/runs/W/chain_W1_s81.log"+D86],
            "6+0": ["~/runs/W/d6_W1_s81.jsonl (arms.W1)", "~/runs/W/chain_W1_s81.log"+D86],
            "5+0": ["~/runs/W/starts_W1_s81.jsonl (splits['1'].start)"],
            "5+1": ["~/runs/W/starts_W1_s81.jsonl (start)", "~/runs/W/x5_W1_s81.jsonl"+HOURS,
                    "~/runs/W/end_W1_s81.json (D's end)", "~/runs/W/chain_W1_s81.log"+X5]}),
        (v0(P["D"]), {"5+1": ["~/runs/W/starts_W1_s81.jsonl (start)", "~/runs/W/x5_W1_s81.jsonl"+WHOLE,
                              "~/runs/W/chain_W1_s81.log"+VAL0_END]}),
        (replace(P["D"], node_price="none"), {"8+0": ["~/runs/W/d8_W0_s81.jsonl (16 rows, arms.W0; orig)"]}),
        (replace(P["D"], node_price="general"), {"8+0": ["~/runs/W/d8_W2_s81.jsonl (14 of 16 rows, arms.W2; orig)"]}),
        (P["VAL0"], {p: [f"VA's phase O rows (seed 81; starts starts_o_VA_*), point {p}"]
                     for p in ("8+0", "6+0", "5+0")}),
        (P["VAL0"], {"5+1": ["~/runs/R/r3_K100_s81.jsonl (A half only; repo copy "
                             "experiments/node_miqp/phaseR/r3_K100_s81.jsonl)",
                             "~/runs/P0/m_VAL0_s81.jsonl (M days, d4dcee6; repo copy "
                             "experiments/node_miqp/P0/m_VAL0_s81.jsonl)"]}),
        (replace(P["VAL0"], climb="D3"), {"5+1": ["~/runs/S2/d3_s81.jsonl (from VAL0's starts, --arm VAL0; repo copy "
                                                  "experiments/node_miqp/phaseS/d3_s81.jsonl)"]}),
        (replace(P["VAL0"], climb="D1"), {"5+1": ["~/runs/S2/d1_s81.jsonl (from VAL0's starts, --arm VAL0; repo copy "
                                                  "experiments/node_miqp/phaseS/d1_s81.jsonl)"]}),
        (P["D3"], {"5+1": ["~/runs/W/starts_W1_s81.jsonl (start: the W1 chain's, D's 5 + 0)",
                           "~/runs/W/x5_DD3_s81.jsonl"+HOURS, "~/runs/W/end_DD3_s81.json (D's end, --loop-arm W1)",
                           "~/runs/W/phaseDD3.log"+X5]}),
        (P["P2"], {"8+0": [P2+"d8_p2.jsonl"], "6+0": [P2+"d6_p2.jsonl"], "5+0": [P2+"starts_p2.jsonl"],
                   "5+1": [P2+"starts_p2.jsonl (start)", P2+"x5_p2.jsonl (hours)", P2+"end_p2.json (D's end)"]}),
    ]
    table = {(options.digest(options.effective(o, p)), p): fs for o, files in want for p, fs in files.items()}
    assert len(table) == sum(len(files) for _, files in want)
    assert {k: v["files"] for k, v in options.REGISTERED.items()} == table
    for o, p in [(P["OPT"], "8+0"), (P["OPT"], "5+1"), (P["D3"], "5+1"), (replace(P["VAL0"], climb="D1"), "5+1")]:
        r = options.registration(o, p)
        assert r["files"] == table[(options.digest(options.effective(o, p)), p)]
    assert options.registration(P["D3"], "5+1")["rev"] == "8190842" and \
        options.registration(P["D3"], "5+1")["machine"] == "server"
