"""python -B -m validation RUNS                  every check over every stored run of the paper and its studies; 1 if anything is refused
python -B -m validation RUNS GROUP [GROUP ...]     only the probing days of these groups, e.g. those of the study of V (settings.EFFECT); a group that has not finished is refused"""

import sys
from pathlib import Path

from . import certs, dual, economics, settings

if len(sys.argv) < 2:
    sys.exit(__doc__)
for g in sys.argv[2:]:
    settings.group_of(g)
    if not (Path(sys.argv[1])/"PIPE"/g/"PASSED").exists():
        sys.exit(f"{g} has not passed in this archive")
bad = False
for name, run in (("settings", settings.main), ("day ends", dual.main), ("money, energy and the cap", economics.main), ("certificates", certs.main)):
    print(f"## {name}\n")
    bad |= run(*sys.argv[1:])
    print()
print("VALIDATION FAILED" if bad else "VALIDATION PASSED")
sys.exit(bad)
