"""One way to read a stored run, for every table of this folder: its files, the trees of a probing day, its certificates and its solver problems. No search, nothing is solved.

FILES. `Group` hands out a file only if its SHA-256 is the one the server wrote. A finished group has SHA256SUMS, which lists every file. While a group still runs, a finished job has only its own list (done.json: the
results and wrong.log, not the other logs). A file on no list is never read; what would need it is "not verified".

TREES of a probing day (end.json). Three different trees, never to be mixed up:
  leader   trees["L0"], start["H_L0"]     the final hourly Leader: the tree that led after the update of hour 24, before any search of the day's end
  own_end  trees["logged"], H_logged      the day's own end (arm VAL0): the lower in H of the polished Leader and a new tree built there. Not the Leader
  result   trees["D"], why["D"]["H"]      the reported tree: the better of the two last searches (PROP's settings), one from new trees and one from the Leader

THREE STATEMENTS about a line, never to be mixed up:
  identified  the found tree has a line with exactly the customers of a true line (needs the truth)
  supported   the score of the TRUE tree gets worse without the line (needs the truth). A size, no decision: 4.6 = ln 100 is the method's margin, but support of 4.6 is not a certificate
  certified   the method's own claim, made without the truth: a junction line (one that holds two or more lines) of the FOUND tree beats every alternative tested by the margin, in the node flip test and in every one-customer move

CERTIFICATES are counted by ../certificates/certificates.py, the one definition of the whole study: only junction lines of the FOUND tree are eligible. correct: eligible true lines that are certified. wrong: eligible false lines
that are certified, out of all of them (the full check, wrong_cert_check.py); None, "not verified", where the archive holds no full check. A true line that passed the test without being a junction line of the found tree is
counted apart (`outside`): PROP would not certify it. The runs' own count of wrong ones covers other lines (false lines of more than half the customers, junction lines or not) and is never used.

SOLVER PROBLEMS stopped at their limit, by purpose: `search` (node and tree problems of the steps that build trees), `questions` (they prepare the day's questions), `certificates`, `fits` (the local fits of the first tree)."""

import hashlib
import json
import sys
from pathlib import Path

sys.path.append(str(Path(__file__).resolve().parents[1]/"certificates"))
import certificates as K  # noqa: E402
import order_gap  # noqa: E402

SEARCH, PURPOSE = ("first_tree", "generation", "reselect", "swap"), dict(questions="questions", certificate="certificates")
UNREAD = lambda name: name == "job.log" or name.endswith(".ok")          # written beside a run and read by no table
sha = lambda raw: hashlib.sha256(raw).hexdigest()
same_tree = lambda A, B: sorted(sorted(C) for C in A) == sorted(sorted(C) for C in B)


# ------------------------------------------------------------------ files
class Group:
    """The finished jobs of one group of the run archive."""

    def __init__(self, pipe, name):
        self.name, self.dir, p = name, Path(pipe)/name, Path(pipe)/name/"SHA256SUMS"
        self.complete, self.sums, self.used = p.exists(), {}, {}
        if self.complete:
            for z in p.read_text(encoding="utf-8").splitlines():
                h, k = z.split(None, 1)
                self.sums[k.lstrip("*").removeprefix("./")] = h
        else:                                                  # the group still runs: each finished job's own list, which done.json itself cannot be on
            for d in sorted(self.dir.glob("jobs/*/done.json")):
                raw = d.read_bytes()
                self.sums.update({f"jobs/{d.parent.name}/{k}": h for k, h in json.loads(raw)["outputs"].items()})
                self.sums[f"jobs/{d.parent.name}/done.json"] = sha(raw)

    def done(self, job):
        return (self.dir/"jobs"/job/"done.json").exists()

    def text(self, job, file):
        k = f"jobs/{job}/{file}"
        raw = (self.dir/k).read_bytes()
        if k not in self.sums:
            raise ValueError(f"{self.name}/{k} has no checksum")
        if sha(raw) != self.sums[k]:
            raise ValueError(f"{self.name}/{k} is not the file the server wrote")
        self.used[k] = self.sums[k]
        return raw.decode("utf-8")

    def json(self, job, file):
        return json.loads(self.text(job, file))

    def row(self, job, file):
        r, = [json.loads(z) for z in self.text(job, file).splitlines() if z.strip()]
        return r

    def problems(self, jobs=None):
        """What is wrong in the archive: a listed file that is missing or changed and, in a finished group, a file that is not listed (but for those that no table reads). jobs: only these."""
        mine = lambda k: k.startswith("jobs/") and (jobs is None or k.split("/")[1] in jobs)
        there = {p.relative_to(self.dir).as_posix(): p for p in self.dir.glob("jobs/*/*") if p.is_file()}
        bad = []
        for k in sorted(set(self.sums) | set(there)):
            if not mine(k):
                continue
            if k not in there:
                bad.append(f"missing: {self.name}/{k}")
            elif k in self.sums:
                if sha(there[k].read_bytes()) != self.sums[k]:
                    bad.append(f"changed: {self.name}/{k}")
            elif self.complete and not UNREAD(k.rsplit("/", 1)[1]) and self.done(k.split("/")[1]):
                bad.append(f"no checksum: {self.name}/{k}")
        for j in jobs or ():
            if not any(k.startswith(f"jobs/{j}/") for k in self.sums):
                bad.append(f"no checksum for any file of {self.name}/{j}")
        return bad


# ------------------------------------------------------------------ the trees of a probing day
def day_trees(e):
    """{leader, own_end, result}: (tree, H). e: the day's record in end.json."""
    return dict(leader=(e["trees"]["L0"], e["start"]["H_L0"]), own_end=(e["trees"]["logged"], e["H_logged"]), result=(e["trees"]["D"], e["why"]["D"]["H"]))


def leader_log(day, start, last):
    """What the day's log holds about its Leader. Every hour it names the Leader after that hour's update; it holds no trees. "T" is the tree that the questions of the time were built from: the start tree, until new questions
    are built from a new Leader (`asked`). So the hourly trees are known only while no questions were built again: then every hour named "T" had the start tree. last: the final Leader (trees["L0"])."""
    H = day["hourly"]
    again, names = [h["hour"] for h in H if h["asked"]], sorted({h["lead"] for h in H})
    known = not again and names == ["T"]
    if known and not same_tree(start, last):
        raise ValueError("the log says that the start tree led in every hour, but the final Leader is another tree")
    return dict(updates=len(H), names=names, questions_built_again=again, start_tree_in_every_hour=True if known else None, final_is_start=same_tree(start, last), asked=sorted({q for h in H for q in (*h["open"], *h.get("closed", {}))}))


# ------------------------------------------------------------------ certificates
def _certificates(f, tree, flags, full, source):
    F = K.facts(f)
    q = K.of_tree(F, tree, flags, full)
    tested = {tuple(sorted(L)): bool(c) for L, c in zip(F["roots"], flags) if tuple(sorted(L)) in K.groups(tree, F["n"])}
    return dict(certified=q["certified"], false_cert=q["false_cert"], untested=q["untested"], outside=q["outside"],
                certificates=dict(lines=K.certified_lines(tree, F["n"], tested), outside=K.certified_lines(tree, F["n"], tested, True), eligible_true=q["eligible_true"], eligible_false=q["eligible_false"],
                                  junction_true=len(F["roots"]), source=source))


def passive_certificates(f, arm, false_cabinets):
    """A run on ordinary days (row.json): its own full check. SB makes no certificates."""
    if "certified" not in arm:
        return {}
    return _certificates(f, arm["tree"], arm["certified"], K.row_check(false_cabinets), "row.json")


def day_certificates(f, e, day):
    """The reported tree of a probing day (end.json)."""
    return _certificates(f, e["trees"]["D"], *K.day_answers(e, day), "end.json")


def start_certificates(f, start, days):
    """A start (start.jsonl) has no full check of its own. That of its tree, on its own days, is in the log of every probing day that begins from it. days: [(Group, job)]."""
    found = []
    for G, job in days:
        if not G.done(job) or f"jobs/{job}/wrong.log" not in G.sums:
            continue
        assert same_tree(G.row(job, "day.jsonl")["splits"]["1"]["start"]["tree"], start["tree"]), (job, "begins from another tree")
        found.append(K.start_check(G.text(job, "wrong.log")))
    assert all(q == found[0] for q in found), (f.name, "two full checks of one tree differ")
    return _certificates(f, start["tree"], start["certified"], found[0] if found else None, f"wrong.log of {len(found)} probing days" if found else "no full check with a checksum yet")


certificate_cell = certificate_sum = K.cell                 # correct / wrong of one tree, or of several; "none made", "not verified"


# ------------------------------------------------------------------ solver problems
def solver(log):
    """log: a list of problems, or a day end's {search: list}. stopped / solves / gap: the tree searches; `other`: [stopped, all] of the other purposes; `at`: the stopped problems of the searches."""
    L = [("", s) for s in log] if isinstance(log, list) else [(w, s) for w, S in log.items() for s in S]
    n = dict(questions=[0, 0], certificates=[0, 0], fits=[0, 0])
    solves, at = 0, []
    for w, s in L:
        bad = s["status"] != 2
        assert s["status"] in (2, 9), ("a solver state that is neither solved nor stopped at the limit", s["status"])
        if s["kind"] not in ("node", "tree"):
            n["fits"][0] += bad
            n["fits"][1] += 1
        elif s["step"] in PURPOSE:
            n[PURPOSE[s["step"]]][0] += bad
            n[PURPOSE[s["step"]]][1] += 1
        else:
            assert s["step"] in SEARCH, ("a step with no purpose", s["step"])
            solves += 1
            if bad:
                assert s["gap"] is not None, "a stopped problem without a bound"
                at.append(dict(search=w[:1], step=s["step"], seconds=round(s["seconds"]), gap=round(s["gap"], 2)))
    gaps = [s["gap"] for w, s in L if s["status"] != 2 and s["kind"] in ("node", "tree") and s["step"] in SEARCH]
    return dict(solves=solves, stopped=len(at), gap=max(gaps, default=0.), other=n, at=at)


def add_other(Q):
    """'questions a / b, certificates c / d, fits e / f' summed over runs; only the purposes with problems."""
    T = {k: [sum(q["other"][k][i] for q in Q) for i in (0, 1)] for k in ("questions", "certificates", "fits")}
    return ", ".join(f"{k} {a} / {b}" for k, (a, b) in T.items() if b) or "none"


def orders(hourly):
    """The hourly order problems of a day: all, stopped, and the relative gap of all of them to their bound (../certificates/order_gap.py)."""
    S = [h["solver"] for h in hourly if h.get("solver")]
    assert all(s["status"] in ("optimal", "time limit") for s in S), {s["status"] for s in S}
    return order_gap.summary([(s["J"], s["bound"], s["status"] != "optimal") for s in S])


# ------------------------------------------------------------------ comparing
def differences(new, old, limit=60):
    """The lines of two texts that differ."""
    import difflib
    if Path(new).suffix not in (".md", ".tex", ".json", ".sha256", ".txt"):
        return ["(not a text file)"]
    a, b = (Path(p).read_text(encoding="utf-8").splitlines() if Path(p).exists() else [] for p in (old, new))
    D = [z[:400] for z in difflib.unified_diff(a, b, "reference", "made again", lineterm="", n=0) if not z.startswith("@@")]
    return D[:limit]+([f"... {len(D)-limit} more"] if len(D) > limit else [])
