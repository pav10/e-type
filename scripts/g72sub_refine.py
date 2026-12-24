#!/usr/bin/env python3
"""Stronger upper bounds for the best candidates of the scan: progressive BKZ up to block 55 on 4 rerandomised bases
for L and for N = lift(W) + p Gamma72.  usage: g72sub_refine.py top [part nparts]   -> results/g72sub_refined.json"""
import sys, os, json, glob
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import g72sub_test as T
SCR = "/tmp/claude-0/s/163932664219/scratchpad/agentG"
top = int(sys.argv[1]); part = int(sys.argv[2]) if len(sys.argv) > 2 else 0; nparts = int(sys.argv[3]) if len(sys.argv) > 3 else 1
recs = []
for fn in glob.glob(os.path.join(SCR, "cand*.txt.res0")) + glob.glob(os.path.join(SCR, "rand*.txt.res0")):
    for l in open(fn):
        r = json.loads(l); r["file"] = fn[:-5]; recs.append(r)
recs.sort(key=lambda r: (-r["product"], -r["minL"], r["label"], r["i"]))
# at most 2 per label so that different groups are represented
seen = {}; sel = []
for r in recs:
    if seen.get(r["label"], 0) < 2: sel.append(r); seen[r["label"]] = seen.get(r["label"], 0) + 1
    if len(sel) == top: break
out = []
for k, r in enumerate(sel):
    if k % nparts != part: continue
    line = open(r["file"]).read().split("\n")[r["i"]].split(); p = int(line[1]); d = int(line[2])
    W = np.array([int(c) for c in line[3].split(",")], dtype=np.int64).reshape(d, 72)
    BL, BN = T.lattices(W, p)
    mL, v = T.shortest(BL, 55, tries=4, seed=1); mN, w = T.shortest(BN, 55, tries=4, seed=2)
    o = {"label": r["label"], "i": r["i"], "p": p, "d": d, "scan": [r["minL"], r["minN"]], "refined": [min(mL, r["minL"]), min(mN, r["minN"])],
         "product_bound": min(mL, r["minL"]) * min(mN, r["minN"]) / p**2, "W": W.tolist(), "short_L": v, "short_N": w}
    out.append(o); print({k_: v_ for k_, v_ in o.items() if k_ not in ("W", "short_L", "short_N")}, flush=True)
    json.dump(out, open(os.path.join(SCR, "refined_%d.json" % part), "w"))
