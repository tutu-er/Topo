"""The audit of every certificate count in the run archive (2026-12-28), from the stored trees, answers and logs. Nothing is searched or solved.

    python -B audit.py RUNS FACTS OUT.json     RUNS: the run archive; FACTS: the folder with facts.py's four files

For every tree with certificates: the eligible lines by certificates.py; correct and wrong; and the numbers that the readers gave before (`old`), so that every difference is listed."""
import json
import re
import sys
from collections import defaultdict
from pathlib import Path

import certificates as K

load = lambda p: json.loads(Path(p).read_text(encoding="utf-8"))
rows = lambda p: [json.loads(z) for z in open(p, encoding="utf-8") if z.strip()]
same = lambda A, B: sorted(sorted(L) for L in A) == sorted(sorted(L) for L in B)


class Audit:
    def __init__(self, runs, facts):
        self.runs, self.F, self.R, self.bad = Path(runs), {}, [], []
        for k in ("main", "real", "merged", "screened"):
            self.F.update(load(Path(facts)/f"{k}.json"))

    def add(self, group, case, point, method, tree, found, certified, full, old_wrong, source, key=None, job=None):
        """old_wrong: the wrong certificates the readers gave for this tree (None: they gave none)."""
        f = self.F[key or case]
        try:
            q = K.count(tree, f["n"], f["truth"], K.answers(f["roots"], found, certified), full)
        except ValueError as e:
            self.bad.append(f"{group} {case} {point} {method}: {e}")
            return
        self.R.append(dict(group=group, case=case, point=point, method=method, job=job, **q, old_certified=sum(map(bool, certified)), old_wrong=old_wrong, source=source))

    # -------------------------------------------------------------- the forms in which the archive keeps an answer
    @staticmethod
    def checked(L):
        """The full check stored with a passive run."""
        return dict(tested=len(L), wrong=sum(bool(z["decided"]) for z in L), lines=[z["line"] for z in L])

    @staticmethod
    def side(text, name):
        """The line `name` of a day's wrong.log: (tested, wrong)."""
        if "skipped:" in text:
            raise ValueError("wrong.log left a tree out")
        z, = [[c.strip() for c in s.strip("| ").split("|")] for s in text.splitlines() if s.startswith(f"| {name} |")]
        return dict(tested=int(z[2]), wrong=int(z[3]))

    def end(self, group, name, point, method, e, day, job=None):
        z = e["cert_source"]["D"]
        if z["logged"]:
            if not same(e["trees"]["D"], day["tree"]):
                self.bad.append(f"{group} {name} {method}: the reported tree is said to be the day's own, but is not")
            found, cert, c = day["found"], day["certified"], z["full"]
        else:
            out, c = e["outcomes"]["D"]
            found, cert = out["found"], out["certified"]
        full = dict(tested=c["false_cabinets"], wrong=c["full_wrong"], wrong_lines=[q["line"] for q in c["full"]])       # `full` names the certified ones
        self.add(group, name, point, method, e["trees"]["D"], found, cert, full, c["full_wrong"], "end.json", job=job)

    # -------------------------------------------------------------- the main cases
    def main_cases(self):
        W = self.runs
        full = load(W/"PAPER/passive_full.json")
        for d in (8, 6):
            Q = {c["case"]: self.checked(c["lines"]) for c in full[f"d{d}_E2P_s8186.jsonl"]["cases"]}
            assert full[f"d{d}_E2P_s8186.jsonl"]["trees"] == 96
            for r in rows(W/f"E2P/d{d}_E2P_s8186.jsonl"):
                name = r["feeder"]["name"]
                for arm, key in (("WGT", "PROP"), ("W0T", "PROP-price"), ("W0NT", "PROP-price-reselect"), ("WGBT", "PROP-nodeMIQP")):
                    a = r["arms"][arm]
                    self.add("E2P", name, f"{d}+0", key, a["tree"], a["found"], a["certified"], Q.get(name) if arm == "WGT" else None, Q.get(name, dict(wrong=0))["wrong"] if arm == "WGT" else None,
                             "PAPER/passive_full.json" if arm == "WGT" else "no full check stored")
        S, logs = {}, defaultdict(list)
        for p in sorted((W/"WGT_full/parts").glob("starts_WGT_s*.jsonl")):
            S.update({r["feeder"]: r["splits"]["1"]["start"] for r in rows(p)})
        for part in ("P13S81", "P13S82to86"):
            E = load(W/f"P13/{part}/prop_end.json")
            for r in rows(W/f"P13/{part}/plan.jsonl"):
                self.end("P13", r["feeder"], "5+1", "PROP", E[r["feeder"]], r["splits"]["1"]["days"][0])
            for p in sorted((W/f"P13/{part}/jobs").glob("*/day.jsonl")):
                r, = rows(p)
                s, name = r["splits"]["1"], r["feeder"]
                self.end("P13", name, "5+1", s["baseline"]["rule"], load(p.parent/"end.json")[name], s["days"][0], job=p.parent.name)
                assert same(s["start"]["tree"], S[name]["tree"]), p
                logs[name].append(self.side((p.parent/"wrong.log").read_text(encoding="utf-8"), "start"))
        for name, s in S.items():
            L = logs[name]
            if any(q != L[0] for q in L):
                self.bad.append(f"P13 {name}: the full checks of its start differ")
            self.add("WGT_full", name, "5+0", "PROP", s["tree"], s["found"], s["certified"], L[0] if L else None, 0, f"wrong.log of {len(L)} days")
        E = load(W/"P1_closedR/end_WGTnoord_s8186.json")
        D = {r["feeder"]: r["splits"]["1"]["days"][0] for r in rows(W/"P1_closedR/x5_WGTnoord_s8186.jsonl")}
        for name, e in E.items():
            if e["cert_source"]["D"]["logged"] and name not in D:
                self.bad.append(f"P1_closedR {name}: no day row for the reported tree")
                continue
            self.end("P1_closedR", name, "5+1", "NOORD", e, D.get(name))

    def rows_file(self, group, path, key, point, method, merged=False):
        for r in rows(path):
            if r.get("failed"):
                self.bad.append(f"{group} {r['key']}: a failed run")
                continue
            (arm, a), = r["arms"].items()
            if arm == "SB":
                continue
            self.add(group, r["feeder"]["name"], point(r), method(r), a["tree"], a["found"], a["certified"], self.checked(r["false_cabinets"]), sum(z["decided"] for z in r["false_cabinets"]), "row")

    # -------------------------------------------------------------- the queue's groups
    def group(self, D):
        g = D.name
        seen = {}
        for p in sorted(D.glob("jobs/*/start.jsonl")):
            r, = rows(p)
            s = seen[p.parent.name] = (r["feeder"], r["splits"]["1"]["start"], f"{r['splits']['1']['start']['hours']//24}+0", [])
        for p in sorted(D.glob("jobs/*/row.json")):
            r = load(p)
            for arm, a in (r.get("arms") or {}).items():
                if arm == "SB":
                    continue
                key = None
                if g == "RF2":
                    x, k, d, _, ohm = r["key"].split("|")
                    key = f"{x}|{k}|{d}|{ohm}"
                    if sorted(map(sorted, r["truth"])) != sorted(map(sorted, self.F[key]["truth"])):
                        self.bad.append(f"RF2 {key}: another truth")
                name = r.get("case") or (r["feeder"]["name"] if isinstance(r.get("feeder"), dict) else None) or r["key"]
                if not isinstance(name, str) or name not in self.F and not key:
                    name = r["feeder"]["name"]
                self.add(g, key or name, f"{r.get('days') or r['feeder']['hours']//24}+0"+(f" noise x{r['noise']:g}" if r.get("noise", 1) != 1 else ""), f"PROP ({arm})" if arm != "WGT" else "PROP", a["tree"], a["found"],
                         a["certified"], self.checked(r["false_cabinets"]), sum(z["decided"] for z in r["false_cabinets"]), "row.json", key=key, job=p.parent.name)
        for p in sorted(D.glob("jobs/*/end.json")):
            r = rows(p.parent/"day.jsonl")[-1]
            s = r["splits"]["1"]
            m = re.fullmatch(r"([a-z]+)(\d*)_.*?(?:_(\d+)p(\d+))?", p.parent.name)
            kind, d, x, k = m.groups()
            self.end(g, r["feeder"], f"{x}+{k}" if x else f"5+{d if d in ('2', '3') else 1}", dict(noord="NOORD", proposed="PROP").get(kind, kind+d), load(p)[r["feeder"]], s["days"][-1], job=p.parent.name)
            if (p.parent/"wrong.log").exists():
                self.starts[r["feeder"]].append((s["start"]["tree"], self.side((p.parent/"wrong.log").read_text(encoding="utf-8"), "start"), f"{g}/{p.parent.name}"))
        for job, (name, s, point, _) in seen.items():
            self.pending.append((g, job, name, s, point))

    def queue(self):
        self.starts, self.pending = defaultdict(list), []
        for D in sorted((self.runs/"PIPE").iterdir()):
            if (D/"jobs").is_dir():
                self.group(D)
        for g, job, name, s, point in self.pending:
            L = [(q, w) for T, q, w in self.starts[name] if same(T, s["tree"])]
            if any(q != L[0][0] for q, _ in L):
                self.bad.append(f"{g} {job}: the full checks of its tree differ")
            self.add(g, name, point, "PROP", s["tree"], s["found"], s["certified"], L[0][0] if L else None, None, f"wrong.log of {len(L)} days", job=job)


def main(runs, facts, out):
    A = Audit(runs, facts)
    A.main_cases()
    A.rows_file("ROB", A.runs/"ROB/rows.jsonl", None, lambda r: f"8+0 {r['condition']}", lambda r: "PROP")
    A.rows_file("RF_repaired", A.runs/"RF_repaired/rows.jsonl", None, lambda r: r["key"].split("|")[-2]+"+0" if not r["key"].startswith("same") else "8+0 repeat of a main case", lambda r: "PROP")
    A.queue()
    Path(out).write_text(json.dumps(dict(records=A.R, bad=A.bad)), encoding="utf-8")
    T = defaultdict(list)
    for q in A.R:
        T[q["group"], q["point"], q["method"]].append(q)
    print("| group | point | method | trees | eligible true / false | correct: before -> now | outside | untested | wrong: before -> now | not verified |\n|---|---|---|---:|---|---|---:|---:|---|---:|")
    for k, Q in sorted(T.items()):
        t, s = K.total(Q), lambda n: sum(q[n] or 0 for q in Q)
        print(f"| {' | '.join(k)} | {len(Q)} | {s('eligible_true')} / {s('eligible_false')} | {s('old_certified')} -> {t['certified']} | {s('outside')} | {t['untested']} | {s('old_wrong')} -> {t['false_cert']} | {t['unverified']} |")
    print(len(A.R), "trees;", len(A.bad), "problems")
    for z in A.bad[:30]:
        print("  ", z)


if __name__ == "__main__":
    main(*sys.argv[1:4])
