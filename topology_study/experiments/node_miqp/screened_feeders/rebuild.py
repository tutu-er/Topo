"""The tables of the screened feeders made again from the stored runs, and compared with the ones in this folder. No search. About a minute.

  check PIPE KEPT     every input file against its checksum, every reading and table made in a temporary folder and compared. Writes nothing
  accept PIPE KEPT    the same; then, only if all of it could be made, the files that changed take the place of the old ones and tables.sha256 is written again

PIPE: the run archive. KEPT: the folder of the kept readings (SF/read_all.json, X3M/read.json, X2M/read.json, LONG/read.json, LONGS/read.json: per-case data, not in the repository; their checksums are in tables.sha256).
RESULTS_LINES.md is made from kept calculations (KEEPS), whose checksums are compared; they take minutes to make again: sf_lines.py causes, lines, ends.
A file with a part written by hand keeps that part: only what follows its first generated heading is compared and replaced. The two case studies have their own script (case_study/run.sh)."""

import os
import subprocess
import sys
import tempfile
from pathlib import Path

import stored

HERE = Path(__file__).resolve().parent
# name: script, SF_KIND, kept reading, table, the heading where the generated part begins (None: the whole file)
STUDIES = {"SF": ("sf_read.py", None, "SF/read_all.json", "RESULTS_RUNS.md", None), "X3M": ("x3m_read.py", "S3M", "X3M/read.json", "RESULTS_X3M.md", "## The three priority cases"), "X2M": ("x3m_read.py", "S2M", "X2M/read.json", "RESULTS_X2M.md", "## All 8 cases"),
           "LONG": ("long_read.py", None, "LONG/read.json", "RESULTS_LONG.md", "## F101, 39 customers"),
           "LONGS": ("longs_read.py", None, "LONGS/read.json", "RESULTS_LONGS.md", "## Accuracy")}
KEEPS = [f"SF/{n}.json" for n in ("causes_P20", "causes_P8", "causes_X20", "causes_X8", "causes_ML", "causes_M6", "lines", "ends")]
GROUPS = ("SFM1", "SFP20", "SFM2", "SFM2b", "SFH6", "SFML", "SFP8", "SFX20", "SFX8", "X3MA", "X3MB", "X2M", "LONGP", "LONG5", "LONG10", "LONGS2", "LONGS3")


def split(text, head):
    """(the part written by hand, the generated part)"""
    if head is None:
        return "", text
    assert text.count(f"\n{head}\n") == 1, head
    i = text.index(f"\n{head}\n")+1
    return text[:i], text[i:]


def make(pipe, kept, new):
    """Every reading and table in the folder `new`, the studies beside each other; LONGS after LONG, since it compares its scenario 0 with that reading."""
    code = f"import sys; sys.path.insert(0, {str(HERE)!r}); import sf_lines as R; R.show({','.join(str(kept/k) for k in KEEPS[:6])!r}, {str(kept/KEEPS[6])!r}, {str(new/'LINES.md')!r}, {str(kept/KEEPS[7])!r})"
    P = [("LINES", subprocess.Popen([sys.executable, "-B", "-c", code], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, encoding="utf-8"))]
    def study(n, *more):
        script, kind = STUDIES[n][:2]
        env = dict(os.environ, **({"SF_KIND": kind} if kind else {}))
        code = f"import sys; sys.path.insert(0, {str(HERE)!r}); import {script[:-3]} as R; R.measure({', '.join(repr(str(a)) for a in (pipe, new/(n+'.json'), *more))}); R.show({str(new/n)+'.json'!r}, {str(new/n)+'.md'!r})"
        return n, subprocess.Popen([sys.executable, "-B", "-c", code], env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, encoding="utf-8")
    P += [study(n) for n in STUDIES if n != "LONGS"]
    out = {n: (p.communicate()[0], p.returncode) for n, p in P}
    if out["LONG"][1] == 0:
        n, p = study("LONGS", new/"LONG.json")
        out[n] = (p.communicate()[0], p.returncode)
    for n, (text, code) in out.items():
        assert code == 0, f"{n}: {text[-1500:]}"


def run(pipe, kept, take=False):
    kept, ok = Path(kept), []
    say = lambda t, good, more="": (ok.append(bool(good)), print("ok   " if good else "WRONG", t, more, flush=True))
    bad = {g: stored.Group(pipe, g).problems() for g in GROUPS}
    say(f"inputs: {len(GROUPS)} groups, every file on its list and unchanged", not any(bad.values()) and all(stored.Group(pipe, g).complete for g in GROUPS), str([z for v in bad.values() for z in v][:3] or ""))
    if not all(ok):
        return 1
    with tempfile.TemporaryDirectory() as t:
        new, place = Path(t), {}
        make(pipe, kept, new)
        place["RESULTS_LINES.md"] = (new/"LINES.md", HERE/"RESULTS_LINES.md")
        for n, (_, _, reading, table, head) in STUDIES.items():
            hand, _ = split((HERE/table).read_text(encoding="utf-8"), head)
            text = hand+split((new/f"{n}.md").read_text(encoding="utf-8"), head)[1]
            (new/f"{n}.md").write_text(text, encoding="utf-8", newline="\n")
            place[reading], place[table] = (new/f"{n}.json", kept/reading), (new/f"{n}.md", HERE/table)
        p, now = HERE/"tables.sha256", {k: stored.sha(b.read_bytes()) if b.exists() else None for k, (_, b) in place.items()}
        now.update({k: stored.sha((kept/k).read_bytes()) for k in KEEPS})
        listed = dict(reversed(z.split()) for z in p.read_text(encoding="utf-8").splitlines()) if p.exists() else {}
        if not take:
            say("references: tables.sha256 lists every file, and none was changed since", listed == now, str([k for k in {**now, **listed} if listed.get(k) != now.get(k)] or ""))
        for k, (a, b) in place.items():
            same = stored.sha(a.read_bytes()) == now[k]
            if take:
                print("same   " if same else "CHANGED", k)
            else:
                say(f"{k} is made again, byte for byte", same)
            if not same:
                print("\n".join("      "+z for z in stored.differences(a, b, 40)))
                if take:
                    b.write_bytes(a.read_bytes())
        if take:
            p.write_text("".join(f"{h}  {k}\n" for k, h in {**now, **{k: stored.sha(b.read_bytes()) for k, (_, b) in place.items()}}.items()), encoding="utf-8", newline="\n")
    print("ALL CHECKS PASSED" if all(ok) else "SOMETHING IS WRONG", len(ok))
    return 0 if all(ok) else 1


if __name__ == "__main__":
    a = sys.argv[1:]
    sys.exit(run(*a[1:], take=dict(check=False, accept=True)[a[0]]))
