"""The certificates of every stored day end, counted from the lines themselves with the one definition (../certificates/certificates.py). Plain Python.

Reuse. The day's own end may have tested the same tree already. Its answers are reused for the DUAL result only if that is the day's whole tree, line by line (leader_fixed.cert_reuse; checked again here by certificates.day_answers);
otherwise the DUAL tree was tested anew (`outcomes`). For each tree the full check must have tested as many false junction lines as the tree has, and every line it certified must be one of them."""

import json
import sys
from collections import Counter, OrderedDict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"certificates"))
import certificates as K  # noqa: E402

from . import settings  # noqa: E402


def main(runs, *groups):
    F = {k: v for n in ("main", "real", "screened") for k, v in json.loads((Path(runs)/f"EVID/facts/{n}.json").read_text(encoding="utf-8")).items()}
    T, bad = OrderedDict(), []
    for g, job, method, rep, psi, case, r, e in settings.days(runs, groups):
        t = T.setdefault((g, method), Counter())
        try:
            own = {tuple(sorted(L)) for L in e["trees"]["D"]} == {tuple(sorted(L)) for L in r["splits"]["1"]["days"][0]["tree"]}
            if e["cert_source"]["D"]["logged"] and not own:
                raise ValueError("the day's certificates are reused for another tree")
            q = K.of_tree(F[case], e["trees"]["D"], *K.day_answers(e, r["splits"]["1"]["days"][0]))
        except (ValueError, KeyError) as x:
            bad.append(f"{g} {job} {case}: {x}")
            continue
        t.update(days=1, reused=int(e["cert_source"]["D"]["logged"]), other=int(not own), correct=q["certified"], wrong=q["false_cert"] or 0, unknown=int(q["false_cert"] is None), eligible=q["eligible_true"], false=q["eligible_false"], untested=q["untested"],
                 outside=q["outside"])
    print("| group, rule | day ends | DUAL tree other than the day's own | answers reused from the day | true junction lines found | certified: correct | false junction lines, all tested | certified: wrong | not verified (trees) | true lines without an answer | "
          "passed the test but no junction line |\n|---|"+"---:|"*10)
    for (g, m), t in T.items():
        print(f"| {g}, {m} | {t['days']} | {t['other']} | {t['reused']} | {t['eligible']} | {t['correct']} | {t['false']} | {t['wrong']} | {t['unknown']} | {t['untested']} | {t['outside']} |")
    print("CERTIFICATES PASSED" if not bad else f"{len(bad)} REFUSED", sum(t["days"] for t in T.values()), "day ends")
    print("\n".join(bad[:20]))
    return bool(bad)


if __name__ == "__main__":
    sys.exit(main(*sys.argv[1:]))
