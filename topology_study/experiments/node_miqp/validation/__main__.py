"""python -B -m validation RUNS      every check over every stored run; 1 if anything is refused."""

import sys

from . import certs, dual, economics, settings

if len(sys.argv) != 2:
    sys.exit(__doc__)
bad = False
for name, run in (("settings", settings.main), ("day ends", dual.main), ("money, energy and the cap", economics.main), ("certificates", certs.main)):
    print(f"## {name}\n")
    bad |= run(sys.argv[1])
    print()
print("VALIDATION FAILED" if bad else "VALIDATION PASSED")
sys.exit(bad)
