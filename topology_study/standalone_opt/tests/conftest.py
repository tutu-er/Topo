"""The `slow` marker (DESIGN.md 10): test_slow.py runs real jobs with the solver and runs only with `-m slow`."""
import pytest


def pytest_configure(config):
    config.addinivalue_line("markers", "slow: real jobs with the solver (run with -m slow)")


def pytest_collection_modifyitems(config, items):
    if "slow" in (config.getoption("-m") or ""):
        return
    skip = pytest.mark.skip(reason="slow: run with -m slow")
    for item in items:
        if "slow" in item.keywords:
            item.add_marker(skip)
