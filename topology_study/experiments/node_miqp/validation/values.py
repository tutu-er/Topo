"""The registered values of the evidence, V = m psi (CNY for one customer's place settled, m = 4.6), and the name that an experiment with one of them has. Plain Python.

One list for every reader. A name holds V as a short tag (`psi312`); each tag stands for exactly one value (312.5), never for its rounded part, and a value or tag that is not in the list is refused: nothing is guessed from
digits. Adding a value means adding a line here, in the plan (effectiveness/eff_job.py, TAG) and in EXPERIMENTS.md. V = 20,000 is the adopted setting; all others are a calibration study and never pass for it."""

DEFAULT = 20000.
VALUES = {"psi19": 19.53125, "psi78": 78.125, "psi312": 312.5, "psi625": 625., "psi1250": 1250., "psi2500": 2500., "psi5000": 5000., "psi20000": DEFAULT, "psi80000": 80000.}
TAGS = {V: t for t, V in VALUES.items()}
assert len(TAGS) == len(VALUES)


class Unregistered(ValueError):
    """A value of the evidence, or its tag, that is not in the list."""


def value(tag):
    """V of a tag."""
    if tag not in VALUES:
        raise Unregistered(f"the value {tag!r} is not registered: {list(VALUES)}")
    return VALUES[tag]


def tag(V):
    """The tag of V; equal to the last bit, or refused. 0 (a day without orders) has none."""
    if isinstance(V, bool) or not isinstance(V, (int, float)) or float(V) not in TAGS:
        raise Unregistered(f"V = {V!r} is not registered: {list(TAGS)}")
    return TAGS[float(V)]


def text(V):
    """V in full: 19.53125, 312.5, 20000 (the format :g would cut the first to 19.5312)."""
    return repr(int(V)) if V == int(V) else repr(float(V))


def point(days, V):
    """The name of an experiment's setting: ordinary days, one probing day, V."""
    return f"{days}+1 V={text(V)}"


def experiment(days, method, repetition, V, case):
    """The unique name of one probing day. V is part of it for every method with orders; a day without orders has none, because V cannot act in it."""
    if method == "NOORD":
        return days, method, repetition, None, case
    tag(V)
    return days, method, repetition, float(V), case
