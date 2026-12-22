"""Write the table of source files (md5, records, code, resource model) into PROVENANCE.md between its two markers.

    python -B sources.py DATA PROVENANCE.md
"""
import json
import os
import sys

CODE = {"d8_SBP2_s": "8190842", "d6_SBP2_s": "8190842", "d5_SBP2_s": "9bdb0ab", "bt_apply": "903f182", "park": "9bdb0ab", "fl_": "903f182",
        "WG_regime": "9bdb0ab", "SBP2_regime": "9bdb0ab"}          # the commit each row records under "code"


def main(data, md):
    S = json.load(open(os.path.join(data, "provenance.json"), encoding="utf-8"))["sources"]
    rows, fl = [], []
    for k, v in S.items():
        code = v.get("code") or next((c for q, c in CODE.items() if q in k), "see the days")
        if "/fl_" in k:
            fl.append((k, v))
            continue
        rows.append(f"| `{k}` | {v['label']} | {v['records']} | `{v['md5'][:8]}` | {code} | {v['version']} |")
    rows.append(f"| `P1_apply/fl_apply_*.jsonl`, `fl_insample_*.jsonl` ({len(fl)} files) | Flynn et al., calibrated | "
                f"{sum(v['records'] for _, v in fl)} | each in provenance.json | 903f182 | no orders |")
    t = open(md, encoding="utf-8").read()
    a, b = "<!-- sources -->\n", "<!-- /sources -->"
    head = "| File (under the local run archive) | What | Records | md5 | Code | Resource model |\n|---|---|---|---|---|---|\n"
    t = t[:t.index(a)+len(a)]+head+"\n".join(rows)+"\n"+t[t.index(b):]
    open(md, "w", encoding="utf-8", newline="\n").write(t)
    print(len(rows), "sources")


if __name__ == "__main__":
    main(*sys.argv[1:3])
