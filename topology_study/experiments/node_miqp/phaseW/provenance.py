#!/usr/bin/env python3
"""Write phaseW/PROVENANCE.md, the D18 provenance manifest of the phaseW rows and logs.

Usage (from topology_study/experiments/node_miqp; the script finds phaseW/ from its own path):

    python -B phaseW/provenance.py [--md5 PATH]... [FILE]...

What it lists: every row file (.jsonl, .json) and log file (.log) that git tracks in phaseW/ (git ls-files), plus
each FILE given on the command line (for example copies placed in phaseW/ but not committed yet).  One table line per
file: md5 (first 8 hex), bytes, row count, the server run directory (~/runs/<dir>/), the code commits and dirty flags
recorded in the rows, penalty kind and eta_hours, arms and switch sets, node MIQPs proved / stopped, the logs that
name the file (or a log's own last line), the md5 records, a kind and the notes commit that added the file.  Below the
table: what each column means, the switch sets of the starts / x5 rows, the driver scripts (.sh) with their md5 against
the server board's, the md5-record check and the local-path check.

--md5 PATH  an md5 record (md5sum output) or a directory whose *.md5 files are read; repeatable.  Only the records'
            file names reach the manifest: a record may hold absolute server paths.

Standard library only (no numpy).  Calls git (ls-files, log, status, rev-parse) in phaseW/.  Writes nothing but
phaseW/PROVENANCE.md (LF line ends), and refuses to write it if its text would contain a local Windows path.
Re-run it after each copy-and-commit step (C1, C2, C3 of the P0 plan): the "notes commit" column can only name commits
that exist when it runs, so files given on the command line show "not committed" until the next run.
"""
import argparse
import hashlib
import json
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
OUT_NAME = "PROVENANCE.md"
ROWS = (".jsonl", ".json")
LOGS = (".log",)
SCRIPTS = (".sh",)

# Kinds (D18; D20 corrected the M-set battery world, so old-world M probing days are superseded).
REFERENCE = {"WG", "WS"}
CONTROL = {"OPT", "OPTW0", "W0", "W1", "W2", "SBP2"}
KIND_ORDER = ["current reference", "control", "historical"]
SUPERSEDED_ROWS = "A valid; M superseded by D20 (old-world M probing days)"
SUPERSEDED_LOG = "its x5 / end M lines superseded by D20 (old-world M probing days)"

# Files whose provenance neither the name nor the logs give (the source is named in the note).
OVERRIDES = {
    "d5_OPT_mech_s81.jsonl": dict(
        kind="historical", run="unknown (PC re-run)",
        note="PC re-run of OPT's 5-day search for its gain log (OPT_REPORT_s81.md, 5 + 0 mechanism); not a server row"),
}

# Driver scripts' md5 as the server board (SERVER_STATUS.md) recorded them when each was placed in ~/runs/<dir>/.
BOARD_SCRIPT_MD5 = {
    "phaseW.sh": "39f9df33", "phaseOPT.sh": "c02f7712", "phaseOPT2.sh": "f9e8d1f4", "phaseOPTW0.sh": "78716e59",
    "phaseOPT86.sh": "e9be578e", "phaseOPT86D.sh": "2655495a", "phaseWGS.sh": "29ae7e2e",
}

LOCAL_PATH = re.compile(r"[A-Za-z]:[\\/]|/[A-Za-z]/Users/|[\\]Users[\\]")
SOLVER_TABLE = '"Solver:"'
SERVER_PATH = re.compile(r"(?:/home/ubuntu|~)/runs/([\w.-]+)/([\w.-]+)")
LOG_COMMIT = re.compile(r"\b(?:commit|from) ([0-9a-f]{7,40})\b")
PLANNED = re.compile(r"^\s*(\d+) [A-Za-z ]+\(([^)]*)\) -> (?:/home/ubuntu|~)/runs/[\w.-]+/([\w.-]+)\s*$", re.M)
MD5_LINE = re.compile(r"^([0-9a-f]{32}) [ *]?(\S+)\s*$", re.M)
LAYOUT = re.compile(r"^main_[A-Za-z0-9]+_[A-Za-z0-9]+_([A-Za-z0-9]+)_\d+_")


def git(*args):
    r = subprocess.run(["git", *args], cwd=HERE, capture_output=True, text=True, encoding="utf-8", errors="replace")
    if r.returncode != 0:
        sys.exit(f"git {' '.join(args)} failed: {r.stderr.strip()}")
    return r.stdout


def commit_maps():
    """file name -> notes commit that added it, and -> the latest commit that touched it."""
    added, last = {}, {}
    for target, extra in ((added, ["--diff-filter=A"]), (last, [])):
        cur = None
        out = git("log", "--no-renames", *extra, "--format=@%h", "--name-only", "--relative", "--", ".")
        for line in out.splitlines():
            if line.startswith("@"):
                cur = line[1:].strip()
            elif line.strip() and cur:
                target.setdefault(os.path.basename(line.strip().strip('"')), cur)
    return added, last


def status_map():
    """file name -> porcelain status code for files that differ from HEAD (untracked: '??')."""
    out = {}
    for line in git("status", "--porcelain", "--untracked-files=all", "--", ".").splitlines():
        if len(line) > 3:
            out[os.path.basename(line[3:].strip().strip('"'))] = line[:2]
    return out


def get(d, *path):
    for k in path:
        if not isinstance(d, dict):
            return None
        d = d.get(k)
    return d


def cell(s):
    return str(s).replace("|", "\\|").replace("\n", " ")


def read_rows(path):
    """(rows, count): a .jsonl file's non-empty lines; a .json file's top-level values (count = top-level keys)."""
    if path.endswith(".jsonl"):
        rows = []
        with open(path, encoding="utf-8") as f:
            for line in f:
                if line.strip():
                    rows.append(json.loads(line))
        return rows, len(rows)
    with open(path, encoding="utf-8") as f:
        obj = json.load(f)
    if isinstance(obj, dict):
        return [v for v in obj.values()], len(obj)
    if isinstance(obj, list):
        return obj, len(obj)
    return [], 0


def feeder_name(row):
    f = row.get("feeder") if isinstance(row, dict) else None
    return f.get("name", "") if isinstance(f, dict) else (f if isinstance(f, str) else "")


def node_counts(solve_log):
    """(n, proved, stopped) over a solve_log's node MIQPs (kind 'node'; Gurobi status 2 proved, 9 stopped)."""
    nodes = [s for s in (solve_log or []) if isinstance(s, dict) and s.get("kind") == "node"]
    return len(nodes), sum(s.get("status") == 2 for s in nodes), sum(s.get("status") == 9 for s in nodes)


def fmt_solves(n, pr, st, trees=None):
    s = f"{pr} / {st} of {n}"
    if n - pr - st:
        s += f", {n - pr - st} other"
    if trees is not None:
        s += f"; {trees} trees with a stop"
    return s


class SwitchSets:
    """Distinct settings of the starts / x5 rows (split switches without the code commit, plus the row budget)."""

    def __init__(self):
        self.ids, self.sets = {}, []

    def id_of(self, sw, budget):
        if not isinstance(sw, dict):
            return None
        s = {k: v for k, v in sw.items() if k != "code"}
        if budget is not None:
            s["budget (row)"] = budget
        key = json.dumps(s, sort_keys=True)
        if key not in self.ids:
            self.ids[key] = f"S{len(self.sets) + 1}"
            self.sets.append(s)
        return self.ids[key]


def row_stats(rows, sets):
    """Commits, penalties, arms, solver counts and A / M halves of one row file's rows."""
    main_codes, start_codes, pens, arms, halves = set(), set(), [], [], {}
    d_n = d_pr = d_st = d_trees = 0
    st_n = st_pr = st_st = dy_n = dy_pr = dy_st = 0
    has_d = has_start = has_days = False
    for r in rows:
        if not isinstance(r, dict):
            continue
        m = LAYOUT.match(feeder_name(r))
        half = ("M" if m.group(1).startswith("M") else "A") if m else "?"
        halves[half] = halves.get(half, 0) + 1
        c = r.get("code")
        if isinstance(c, dict):
            main_codes.add((str(c.get("commit"))[:8], c.get("dirty", "n/r")))
        p = r.get("penalty")
        if isinstance(p, dict):
            pens.append(("", p))
        for a, x in (r.get("arms") or {}).items():
            arms.append(f"arm {a}")
            ns = x.get("node_solves") if isinstance(x, dict) else None
            if ns is not None:
                has_d = True
                st = sum(1 for s in ns if len(s) > 2 and s[2] == 9)
                d_n += len(ns)
                d_pr += sum(1 for s in ns if len(s) > 2 and s[2] == 2)
                d_st += st
                d_trees += st > 0
        if "start_arm" in r:
            arms.append(f"start {r['start_arm']} -> refit {r.get('refit_arm')}")
        elif "refit_arm" in r:
            arms.append(f"refit {r['refit_arm']}")
        if "loop_arm" in r:
            lr = r.get("loop_rule")
            rule = ", ".join(f"{k} {v}" for k, v in lr.items()) if isinstance(lr, dict) else ""
            arms.append(f"loop {r['loop_arm']}" + (f" ({rule})" if rule else ""))
        splits = r.get("splits")
        for sp in (splits.values() if isinstance(splits, dict) else []):
            if not isinstance(sp, dict):
                continue
            for key, codes in (("switches", main_codes), ("start_switches", start_codes)):
                c = get(sp, key, "code")
                if isinstance(c, dict):
                    codes.add((str(c.get("commit"))[:8], c.get("dirty", "n/r")))
            sid = sets.id_of(sp.get("switches"), r.get("budget"))
            if sid:
                arms.append(f"switches {sid}")
            ssid = sets.id_of(sp.get("start_switches"), r.get("budget"))
            if ssid and ssid != sid:
                arms.append(f"start switches {ssid}")
            if isinstance(sp.get("penalty"), dict):
                pens.append(("days ", sp["penalty"]))
            if isinstance(get(sp, "start", "penalty"), dict):
                pens.append(("start ", sp["start"]["penalty"]))
            if isinstance(get(sp, "start", "solve_log"), list):
                has_start = True
                n, pr, st = node_counts(sp["start"]["solve_log"])
                st_n, st_pr, st_st = st_n + n, st_pr + pr, st_st + st
            for day in sp.get("days") or []:
                sl = get(day, "end_trace", "solve_log")
                if isinstance(sl, list):
                    has_days = True
                    n, pr, st = node_counts(sl)
                    dy_n, dy_pr, dy_st = dy_n + n, dy_pr + pr, dy_st + st
    solver = []
    if has_d:
        solver.append(fmt_solves(d_n, d_pr, d_st, d_trees) if d_n else "none (the arm logs no node MIQP)")
    if has_start:
        solver.append("start: " + fmt_solves(st_n, st_pr, st_st))
    if has_days:
        solver.append("day ends: " + fmt_solves(dy_n, dy_pr, dy_st))
    pen_txt = []
    for label, p in pens:
        t = f"{label}{p.get('kind')} / {p.get('eta_hours', 'n/r')}"
        if t not in pen_txt:
            pen_txt.append(t)
    return dict(main_codes=main_codes, start_codes=start_codes, penalty="; ".join(pen_txt) or "-",
                arms="; ".join(dict.fromkeys(arms)) or "-", solver="; ".join(solver) or "-", halves=halves)


def fmt_codes(codes):
    out = []
    for c, d in sorted(codes, key=str):
        out.append(f"{c} " + ("clean" if d is False else "DIRTY" if d is True else f"dirty {d}"))
    return ", ".join(out)


def family(name):
    """(kind, run dir by the name) from the file name's arm token."""
    stem = name.rsplit(".", 1)[0]
    low, parts = stem.lower(), set(stem.split("_"))
    if "wgs" in low or REFERENCE & parts:
        return "current reference", "WGS"
    if "repro" in low:
        return "control", "WGS"
    if CONTROL & parts or low.startswith(("opt2_", "phaseopt", "phasew_", "pytest_opt")):
        return "control", "W"
    return "historical", None


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--md5", action="append", default=[], metavar="PATH",
                    help="md5 record file, or a directory of *.md5 records (repeatable)")
    ap.add_argument("files", nargs="*", help="extra row or log files (e.g. copies not committed yet)")
    a = ap.parse_args()

    paths = {}
    for p in git("ls-files", "--", ".").splitlines():
        if p.strip():
            paths[os.path.basename(p.strip().strip('"'))] = os.path.join(HERE, p.strip().strip('"'))
    extra = set()
    for p in a.files:
        full = os.path.abspath(p)
        if not os.path.isfile(full):
            sys.exit(f"not a file: {p}")
        name = os.path.basename(full)
        if name in paths and os.path.normcase(paths[name]) != os.path.normcase(full):
            sys.exit(f"name clash with a tracked file: {name}")
        paths[name] = full
        extra.add(name)
    names = sorted(n for n in paths if n.endswith(ROWS + LOGS))
    scripts = sorted(n for n in paths if n.endswith(SCRIPTS))

    rec_texts, records = {}, {}
    for p in a.md5:
        files = sorted(os.path.join(p, f) for f in os.listdir(p) if f.endswith(".md5")) if os.path.isdir(p) else [p]
        for f in files:
            rn = os.path.basename(f)
            with open(f, encoding="utf-8", errors="replace") as fh:
                rec_texts[rn] = fh.read()
            for h, n in MD5_LINE.findall(rec_texts[rn]):
                records.setdefault(n.replace("\\", "/").rsplit("/", 1)[-1], []).append((rn, h))

    data, texts = {}, {}
    for n in names + scripts:
        with open(paths[n], "rb") as fh:
            data[n] = fh.read()
        if n.endswith(LOGS):
            texts[n] = data[n].decode("utf-8", errors="replace")

    named_by, run_dirs, planned, log_commits = {}, {}, {}, {}
    sources = list(texts.items()) + [("md5 record " + k, v) for k, v in rec_texts.items()]
    for src, t in sources:
        for d, f in SERVER_PATH.findall(t):
            f = f.rstrip(".")
            if f == src:
                continue
            run_dirs.setdefault(f, {}).setdefault(d, set()).add("md5 record" if src.startswith("md5 record") else "log")
            if src in texts:
                named_by.setdefault(f, set()).add(src)
    for n, t in texts.items():
        log_commits[n] = sorted(set(c[:8] for c in LOG_COMMIT.findall(t)))
        for cnt, paren, f in PLANNED.findall(t):
            if "done" in paren and not re.search(r"\b0 done", paren):
                continue
            planned.setdefault(f, set()).add(int(cnt))

    added, last = commit_maps()
    status = status_map()
    head = git("rev-parse", "--short=7", "HEAD").strip()
    sets = SwitchSets()

    lines, totals, local_hits = [], {}, []
    for n in names:
        is_row = n.endswith(ROWS)
        kind, name_dir = family(n)
        ov = OVERRIDES.get(n, {})
        kind = ov.get("kind", kind)
        notes = [ov["note"]] if "note" in ov else []
        raw = data[n]
        if LOCAL_PATH.search(raw.decode("latin-1")):
            local_hits.append(n)
            notes.append("CONTAINS A LOCAL PATH")
        if b"\r\n" in raw:
            notes.append("CRLF line ends")
        md5 = hashlib.md5(raw).hexdigest()

        # the server run directory
        if "run" in ov:
            run = ov["run"]
        elif n in run_dirs and len(run_dirs[n]) == 1:
            d, src = next(iter(run_dirs[n].items()))
            run = f"~/runs/{d}/ ({' and '.join(sorted(src))})"
        elif n in run_dirs:
            run = "ambiguous: " + ", ".join(f"~/runs/{d}/" for d in sorted(run_dirs[n]))
        else:
            own = {d for f, ds in run_dirs.items() for d in ds if n in named_by.get(f, ())} if not is_row else set()
            if len(own) == 1:
                run = f"~/runs/{own.pop()}/ (its paths)"
            elif name_dir:
                run = f"~/runs/{name_dir}/ (name)"
            else:
                run = "unknown"

        logs_naming = sorted(named_by.get(n, ()))
        if is_row:
            try:
                rows, count = read_rows(paths[n])
            except (ValueError, UnicodeDecodeError) as e:
                rows, count = [], 0
                notes.append(f"unreadable: {type(e).__name__}")
            st = row_stats(rows, sets)
            codes = fmt_codes(st["main_codes"])
            if st["start_codes"] - st["main_codes"]:
                codes += ("; " if codes else "") + "start " + fmt_codes(st["start_codes"])
            if not codes:
                lc = sorted({c for lg in logs_naming for c in log_commits.get(lg, [])})
                codes = "not in rows" + (f"; logs naming it: {', '.join(lc)}" if lc else "")
            rows_txt = str(count)
            superseded = n.startswith(("x5_", "end_"))
            if superseded:
                kind += f"; {SUPERSEDED_ROWS}"
                rows_txt += " (" + ", ".join(f"{h} {c}" for h, c in sorted(st["halves"].items())) + ")"
            if n in planned and count not in planned[n]:
                notes.append(f"{count} of {max(planned[n])} planned (log)")
            tot = totals.setdefault(kind.split(";")[0], [0, 0])
            tot[0] += 1
            tot[1] += count
            shown = (", ".join(logs_naming[:3]) + (f" (+{len(logs_naming) - 3})" if len(logs_naming) > 3 else "")) \
                if logs_naming else "-"
            pen, arms, solver = st["penalty"], st["arms"], st["solver"]
        else:
            rows_txt = "-"
            codes = ("log: " + ", ".join(log_commits[n])) if log_commits[n] else "-"
            mentioned = [f for f, lgs in named_by.items() if n in lgs]
            if any(f.startswith(("x5_", "end_")) for f in mentioned) or re.search(r"_(x5|end)\b", n):
                kind += f"; {SUPERSEDED_LOG}"
            last_line = next((s.strip() for s in reversed(texts[n].splitlines()) if s.strip()), "")
            if n.startswith("chain_") and not last_line.startswith("exit 0"):
                notes.append("last line is not 'exit 0'")
            shown = "last: " + (last_line[:110] + ("..." if len(last_line) > 110 else ""))
            pen = arms = solver = "-"
            tot = totals.setdefault(kind.split(";")[0], [0, 0])

        recs = records.get(n, [])
        if not recs:
            rec = "-"
        else:
            same = sorted({r for r, h in recs if h == md5})
            diff = sorted({(r, h[:8]) for r, h in recs if h != md5})
            rec = ("equal (" + ", ".join(s[:-4] for s in same) + ")") if same else ""
            if diff:
                rec += ("; " if rec else "") + "DIFFERS: " + ", ".join(f"{h} in {r[:-4]}" for r, h in diff)

        if n in extra and status.get(n) == "??":
            commit = "not committed when written"
        else:
            commit = added.get(n, "not committed when written")
            if n in last and last[n] != commit and n in added:
                notes.append(f"changed after adding ({last[n]})")
        if status.get(n, "??") not in ("??",):
            notes.append("working tree differs from HEAD")

        lines.append((KIND_ORDER.index(kind.split(";")[0]) if kind.split(";")[0] in KIND_ORDER else 9,
                      0 if is_row else 1, n,
                      [n, kind, rows_txt, len(raw), md5[:8], rec, run, codes, pen, arms, solver, shown, commit,
                       "; ".join(notes) or "-"]))
    lines.sort(key=lambda t: t[:3])

    out = []
    w = out.append
    n_rows = sum(1 for n in names if n.endswith(ROWS))
    w("# phaseW provenance manifest (D18)")
    w("")
    w(f"Written by `provenance.py` on top of notes commit {head}: {len(names)} files ({n_rows} row files, "
      f"{len(names) - n_rows} logs), {sum(v[1] for v in totals.values())} rows; by kind: "
      + "; ".join(f"{k} {v[0]} row file{'s' if v[0] != 1 else ''}, {v[1]} rows" for k, v in
                                                     sorted(totals.items(), key=lambda kv: KIND_ORDER.index(kv[0])
                                                     if kv[0] in KIND_ORDER else 9) if v[0]) + ".")
    w("Regenerate: `python -B phaseW/provenance.py --md5 <dir of the md5 records> [uncommitted files]` from "
      "`topology_study/experiments/node_miqp`.")
    w("")
    cols = ["file", "kind", "rows", "bytes", "md5", "md5 record", "server run dir", "code commit (dirty)",
            "penalty kind / eta_hours", "arms (switch set)", "node MIQPs proved / stopped", "logs naming it, or last line",
            "notes commit", "note"]
    w("| " + " | ".join(cols) + " |")
    w("| " + " | ".join("---:" if c in ("rows", "bytes") else "---" for c in cols) + " |")
    for *_, row in lines:
        w("| " + " | ".join(cell(x) for x in row) + " |")
    w("")
    w("## Columns")
    w("")
    w("- **file**: the name in phaseW/; rows are `.jsonl` / `.json`, logs `.log`.")
    w("- **kind**: *current reference* = WG / WS (and their run's preflight); *control* = OPT, OPT-W0, W0, W1, W2, "
      "SB-P2 (and the REPRO rows, W2 / W0 re-run at ea6c5b7); *historical* = anything else. x5_* / end_* files: the A "
      "layouts' probing days stay valid; the M layouts' probing days ran in the old M-set battery world, superseded by "
      "D20. A log that names an x5 / end file carries the same mark for its M lines.")
    w("- **rows**: non-empty lines of a .jsonl; top-level keys of a .json; x5 / end also by half (A = A1, A2s2, A2p, "
      "N0; M = M0, M1, M2s, M2p). Logs: -.")
    w("- **bytes**, **md5**: of the file as it is in phaseW/ (first 8 hex of the md5).")
    w("- **md5 record**: the md5 records kept outside the repo (`md5sum` output saved at copy time; named here by file "
      "name only, without .md5, as one holds absolute server paths): *equal (records)*, or *DIFFERS* with the recorded "
      "md5; - = not in any record.")
    w("- **server run dir**: where the file was written on the server, relative to the home directory. *(log)* = a "
      "log in phaseW/ (or *(md5 record)*) names it under that directory; *(its paths)* = a log whose own paths all lie "
      "there; *(name)* = from the arm token in the name (WG, WS, REPRO, wgs: ~/runs/WGS/; OPT, OPT-W0, W0-W2, SB-P2: "
      "~/runs/W/, as the server board's launch entries place them); unknown otherwise.")
    w("- **code commit (dirty)**: the distinct `code` commits recorded in the rows (`row.code` in x + 0 rows; "
      "`splits.<k>.switches.code` and `start_switches.code` in starts / x5 rows), first 8 hex, with the dirty flag. "
      "end_*.json rows record none (*not in rows*, then the commits named by the logs that name the file). Logs: the "
      "commits they name.")
    w("- **penalty kind / eta_hours**: `row.penalty` (x + 0), `splits.<k>.penalty` (*days*, x5 refit) and "
      "`splits.<k>.start.penalty` (*start*); eta_hours None = eta from all passive hours; n/r = not recorded.")
    w("- **arms (switch set)**: `row.arms` keys (x + 0), refit_arm (starts), start_arm -> refit_arm (x5), loop_arm "
      "with its loop_rule (end); switch set ids as listed below.")
    w("- **node MIQPs proved / stopped**: Gurobi status 2 (proved within MIPGap) / 9 (stopped by its time limit) of all "
      f"node MIQPs. x + 0 rows: each arm's `node_solves` (as arm_compare's {SOLVER_TABLE} table counts them), with the "
      "number of trees that hold a stopped one. starts / x5 rows: the `solve_log` entries of kind node in the start "
      "and in each day's end step. end rows hold no node MIQP log (-).")
    w("- **logs naming it, or last line**: for rows, the phaseW logs that name the file under a server path (up to "
      "three); for logs, the last non-empty line.")
    w("- **notes commit**: the notes-branch commit that added the file (`git log --diff-filter=A`); *not committed "
      "when written* for files given on the command line that were not yet committed (re-run after committing them).")
    w("- **note**: rows short of the count their chain log planned, CRLF files, non-'exit 0' chain ends, files changed "
      "after they were added, and the sources of the hand-set entries.")
    w("")
    w("## Switch sets (starts and x5 rows)")
    w("")
    if sets.sets:
        base = sets.sets[0]
        w(f"- **S1**: `{json.dumps(base, sort_keys=True)}`")
        for i, s in enumerate(sets.sets[1:], 2):
            dif = {k: s.get(k, "(absent)") for k in sorted(set(s) | set(base)) if s.get(k) != base.get(k)}
            w(f"- **S{i}**: S1 except `{json.dumps(dif, sort_keys=True)}`")
    else:
        w("- none")
    w("")
    w("## Driver scripts")
    w("")
    w("| script | md5 | bytes | lines | board md5 (server copy) | notes commit |")
    w("| --- | --- | ---: | ---: | --- | --- |")
    for n in scripts:
        h = hashlib.md5(data[n]).hexdigest()[:8]
        b = BOARD_SCRIPT_MD5.get(n)
        bt = "-" if b is None else (f"{b} (equal)" if b == h else f"{b} (DIFFERS)")
        nl = data[n].count(b"\n")
        w(f"| {n} | {h} | {len(data[n])} | {nl} | {bt} | {added.get(n, 'not committed')} |")
    w("")
    w("## md5 records")
    w("")
    if rec_texts:
        w("Read: " + ", ".join(sorted(rec_texts)) + ".")
        missing = sorted(set(records) - set(names))
        differ = sorted(n for n in names if any(h != hashlib.md5(data[n]).hexdigest() for _, h in records.get(n, [])))
        w(f"Files named in a record but not in this manifest: {', '.join(missing) if missing else 'none'}. "
          f"Files whose recorded md5 differs from the file: {', '.join(differ) if differ else 'none'}.")
    else:
        w("No md5 record was given (--md5); the md5 record column is - throughout.")
    w("")
    w("## Local-path check")
    w("")
    w("Files containing a local Windows path: " + (", ".join(local_hits) if local_hits else "none") + ".")
    text = "\n".join(out) + "\n"

    bad = LOCAL_PATH.search(text)
    if bad:
        sys.exit(f"refusing to write {OUT_NAME}: its text holds a local path near {text[max(0, bad.start() - 40):bad.end() + 20]!r}")
    with open(os.path.join(HERE, OUT_NAME), "w", encoding="utf-8", newline="\n") as f:
        f.write(text)
    print(f"wrote {OUT_NAME}: {len(names)} files, {sum(v[1] for v in totals.values())} rows, "
          f"{len(sets.sets)} switch sets, local paths in files: {len(local_hits)}")


if __name__ == "__main__":
    main()
