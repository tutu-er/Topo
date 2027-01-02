"""One definition of a certificate count, for every table of the study (corrected 2026-12-28). Plain Python: no case code, no solver.

ELIGIBLE. A junction line of the IDENTIFIED tree: a line that holds two or more other lines of that tree. These are the lines PROP certifies (Algorithm 1, line 17; probe_cert.cabinet_lines), and the found tree alone
decides which they are. The truth is used only afterwards, to sort them:
  correct        eligible, certified, and a true line (exactly its customers)
  wrong          eligible, certified, and not a true line
  not verified   eligible, but the archive holds no answer for it. Never counted as "not certified" or as "no error"

What the archive holds, and why it is not these counts as they stand:
  - The runs test every TRUE junction line that is in the found tree (`found`, `certified`). On the real feeders such a line may hold fewer than two lines of the found tree. PROP would not certify it, and a false line of
    that kind is never tested. An answer for it is counted apart (`outside`), not as a correct certificate.
  - A true line that is a junction line only in the found tree has no answer (`untested`).
  - The full check (wrong_cert_check.py) tests every false junction line of the found tree. It is used only if it tested exactly those lines.
  - The runs' own count of wrong certificates tests false lines of more than half the customers, junction lines or not. It is neither a part of the full count nor a bound of it, and it is never used.
A tree without false junction lines has no wrong certificate, with or without a check: that zero is verified."""


def groups(tree, n):
    """{the customers of a line: [its lines]}. A tree with an unmetered load has it as leaf n; certificates are about customers."""
    out = {}
    for L in {tuple(sorted(map(int, L))) for L in tree}:
        out.setdefault(tuple(i for i in L if i < n), []).append(L)
    return out


def junction_lines(tree, n):
    """The eligible lines of a tree, by their customers. With an unmetered load, a line with the load and the same line without it are one line, a customer with the load beside it is none, and neither is the line of all
    customers: the same rule as the production package's (ptid/prop/evaluation/certificates.py; corrected 2027-01-02, no stored tree holds the load, so no count changed)."""
    G = {g for g in (frozenset(int(i) for i in L if i < n) for L in tree) if 1 < len(g) < n}
    return {tuple(sorted(g)) for g in G if sum(h < g for h in G) >= 2}


def answers(roots, found, certified):
    """{true junction line that the run found: certified or not}. roots: the case's true junction lines in the order of the run's answers."""
    if not len(roots) == len(found) == len(certified):
        raise ValueError("not one answer for each true junction line")
    if any(c and not g for c, g in zip(certified, found)):
        raise ValueError("a certified line that was not found")
    return {tuple(sorted(map(int, L))): bool(c) for L, g, c in zip(roots, found, certified) if g}


def count(tree, n, truth, tested, full=None):
    """The certificate counts of one tree. truth: all true lines; tested: `answers`; full: None (no full check in the archive) or dict(tested=how many false junction lines, wrong=how many of them certified)
    and, where the archive names them, lines=[all tested] or wrong_lines=[the certified]."""
    E, true = junction_lines(tree, n), {tuple(sorted(map(int, L))) for L in truth}
    there = set(groups(tree, n))
    if set(tested)-there or set(tested)-true:
        raise ValueError("an answer for a line that is not a true line of the found tree")
    good, bad = E & true, E-true
    if full is not None:
        named = lambda k: {tuple(sorted(map(int, L))) for L in full[k]}
        if full["tested"] != len(bad) or ("lines" in full and named("lines") != bad):
            raise ValueError(f"the full check tested {full['tested']} false junction lines, the tree has {len(bad)}, or not the same ones")
        if not 0 <= full["wrong"] <= full["tested"] or ("wrong_lines" in full and (len(named("wrong_lines")) != full["wrong"] or named("wrong_lines")-bad)):
            raise ValueError("the wrong certificates are not false junction lines of the tree")
    return dict(certified=sum(tested.get(L, False) for L in good), false_cert=full["wrong"] if full is not None else 0 if not bad else None,
                eligible_true=len(good), eligible_false=len(bad), untested=len(good-set(tested)), outside=sum(c for L, c in tested.items() if L not in E))


def certified_lines(tree, n, tested, outside=False):
    """The correct certificates of a tree, as lines; or (outside) the true lines that passed the test but are no junction lines of this tree."""
    E = junction_lines(tree, n)
    return [list(L) for L, c in sorted(tested.items(), key=lambda q: (len(q[0]), q[0])) if c and (L in E) != outside]


# ------------------------------------------------------------------ the forms in which the archive keeps the answers
def facts(f):
    """What a count needs of a case (ptid): its size, its true lines, its true junction lines in the order of the runs' answers."""
    return dict(n=f.n, truth=[tuple(map(int, L)) for L in f.truth()[0]], roots=[tuple(map(int, L)) for L in f.root_lines()])


def row_check(false_cabinets):
    """The full check kept with a run on ordinary days."""
    return dict(tested=len(false_cabinets), wrong=sum(bool(z["decided"]) for z in false_cabinets), lines=[z["line"] for z in false_cabinets])


def start_check(log):
    """The full check of the start tree, from the text of a probing day's wrong.log."""
    if "skipped:" in log:
        raise ValueError("the full check left a tree out")
    row, = [[c.strip() for c in z.strip("| ").split("|")] for z in log.splitlines() if z.startswith("| start |")]
    if row[1] != "1":
        raise ValueError("not one start tree in the full check")
    return dict(tested=int(row[2]), wrong=int(row[3]))


def day_answers(e, day):
    """(the run's answers, the full check) of the reported tree D of a probing day (end.json): checked there or, where it is the day's own tree, that tree's answers in the day row with the full check made at the end."""
    z = e["cert_source"]["D"]
    if z["logged"]:
        if day is None or {tuple(sorted(L)) for L in day["tree"]} != {tuple(sorted(L)) for L in e["trees"]["D"]}:
            raise ValueError("the reported tree is said to be the day's own, but the day row does not hold it")
        flags, c, said = day["certified"], z["full"], e["logged_certs"]["certified"]
    else:
        out, c = e["outcomes"]["D"]
        flags, said = out["certified"], c["certified"]
    if sum(map(bool, flags)) != said:
        raise ValueError("two counts of the same answers differ")
    return flags, dict(tested=c["false_cabinets"], wrong=c["full_wrong"], wrong_lines=[q["line"] for q in c["full"]])       # `full` names the certified ones


def of_tree(F, tree, flags, full):
    """The counts of one stored tree. F: `facts`; flags: the run's answer for every true junction line; full: the full check, or None if the archive has none."""
    there = set(groups(tree, F["n"]))
    return count(tree, F["n"], F["truth"], answers(F["roots"], [tuple(sorted(L)) in there for L in F["roots"]], flags), full)


# ------------------------------------------------------------------ sums and cells: a missing answer is never a zero
def total(Q):
    """Sums over trees. false_cert: the wrong certificates of the verified trees; unverified: trees whose false junction lines have no answer; untested: true ones without an answer. made: trees with certificates."""
    made = [q for q in Q if q.get("certified") is not None]
    return dict(trees=len(Q), made=len(made), certified=sum(q["certified"] for q in made), false_cert=sum(q["false_cert"] or 0 for q in made), unverified=sum(q["false_cert"] is None for q in made),
                untested=sum(q.get("untested") or 0 for q in made))


def cell(Q, sep=" / "):
    """'correct / wrong' of one tree or of several; what is not verified is said."""
    t = total([Q] if isinstance(Q, dict) else Q)
    if not t["made"]:
        return "none made"
    if t["made"] != t["trees"]:
        raise ValueError("trees with and without certificates in one sum")
    wrong = "not verified" if t["unverified"] == t["trees"] else str(t["false_cert"])
    part = f" ({t['unverified']} of {t['trees']} not verified)" if 0 < t["unverified"] < t["trees"] else ""
    return f"{t['certified']}{sep}{wrong}{part}"+(f" ({t['untested']} true lines not tested)" if t["untested"] else "")
