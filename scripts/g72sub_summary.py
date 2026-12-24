#!/usr/bin/env python3
"""Summarise the test results (scratch files cand_*.txt.res*) into results/g72sub_summary.json and print a table."""
import sys, os, json, glob, collections, re
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from g72sub_feas import rows
SCR = "/tmp/claude-0/s/163932664219/scratchpad/agentG"
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
names = {}
for r in rows(): names[(r["i1"], r["i2"])] = (r["n1"], r["n2"], r["o1"] * r["o2"])
names[(1, 1)] = ("1", "1", 1)
d = collections.defaultdict(list)
for fn in glob.glob(os.path.join(SCR, "cand*.txt.res*")) + glob.glob(os.path.join(SCR, "rand*.txt.res*")):
    for l in open(fn):
        try: r = json.loads(l)
        except Exception: continue
        d[(r["p"], r["d"], r["label"])].append(r)
out = []; tot = 0
for (p, dd, lab), v in d.items():
    m = re.match(r"p\d+_(\d+)_(\d+)$", lab)
    if m: n1, n2, o = names[(int(m.group(1)), int(m.group(2)))]; grp = "%s x %s" % (n1, n2)
    else: grp = lab.split("_", 1)[1] if "_" in lab else lab; o = 0
    best = max(v, key=lambda r: (r["product"], r["minL"]))
    out.append({"p": p, "d": dd, "label": lab, "group": grp, "order": o, "tested": len(v), "pool_hits": sum(1 for r in v if r.get("pool")),
                "minL_hist": dict(collections.Counter(r["minL"] for r in v)), "minN_hist": dict(collections.Counter(r["minN"] for r in v)),
                "max_minL": max(r["minL"] for r in v), "max_minLdual": max(r["minN"] for r in v) / p**2, "best_product": best["product"], "best_pair": [best["minL"], best["minN"] / p**2]})
    tot += len(v)
out.sort(key=lambda r: (r["p"], -r["d"], -r["order"], r["label"]))
json.dump({"total_tested": tot, "note": "minL, minN are BKZ upper bounds; min L^* = minN / p^2; product = bound for min L * min L^*", "rows": out}, open(os.path.join(ROOT, "results", "g72sub_summary.json"), "w"), indent=0)
print("total tested", tot)
for p, dd in ((5, 17), (5, 16), (7, 14)):
    rr = [r for r in out if r["p"] == p and r["d"] == dd]
    if not rr: continue
    print("p=%d d=%d: %d groups, %d candidates; max min(L) bound %d; best product bound %.1f (%s)" % (p, dd, len(rr), sum(r["tested"] for r in rr), max(r["max_minL"] for r in rr), max(r["best_product"] for r in rr), max(rr, key=lambda r: r["best_product"])["group"]))
    if "-v" in sys.argv:
        for r in rr: print("   %-42s order %5d tested %3d  minL %s  minN %s  best %.1f" % (r["group"][:42], r["order"], r["tested"], sorted(r["minL_hist"].items()), sorted(r["minN_hist"].items()), r["best_product"]))
