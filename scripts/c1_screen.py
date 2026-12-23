#!/usr/bin/env python3
"""Campaign C1 screening: rank-64 lattices  B (x)_{O_K} J  in the genus of 5-modular lattices, target min 18.
Pairs from results/c1_blocks_d<d>.json (scripts/c1_survey.py) and the rank-4 bricks:
  (c) B8  (5-modular rank 8, min 4)   (x) J8 (Hermitian unimodular, O_K-rank 8, Z-min >= 10)
  (b) B16 (5-modular rank 16, min 4)  (x) rank-4 brick with Z-min >= 10
  (a) B16 (min 6)                     (x) rank-4 brick with Z-min >= 6
Each product is checked (rank 64, det 5^32, even), then BKZ looks for a vector of norm <= 16; every vector
found is recomputed with Python integers.  Output: results/c1_screen_d<d>.jsonl (+ survivors' Gram).
usage: c1_screen.py d [block]"""
import sys, os, json, time
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from etype.search import *
d = int(sys.argv[1]); block = int(sys.argv[2]) if len(sys.argv) > 2 else 60
K = ((d + 1) // 4, 1) if d % 4 == 3 else (d // 4, 0)
blocks = load("c1_blocks_d%d.json" % d)
bricks = []
bf = os.path.join(RES, "bricks_d%d_m4.json" % d)
if os.path.exists(bf):
    bricks = [{"kind": "A4", "m": i, "inv": [b["Zmin"], b["kissing"]], "G": pari(b["G"]), "J": pari(b["J"])}
              for i, b in enumerate(json.load(open(bf)))]
pairs = []
for B in blocks:
    if B["kind"] == "B8" and B["inv"][0] == 4:
        pairs += [("c", B, J) for J in blocks if J["kind"] == "J8" and J["inv"][0] >= 10]
    if B["kind"] == "B16" and B["inv"][0] == 4:
        pairs += [("b", B, A) for A in bricks if A["inv"][0] >= 10]
    if B["kind"] == "B16" and B["inv"][0] >= 6:
        pairs += [("a", B, A) for A in bricks if A["inv"][0] >= 6]
print("d = %d: %d pairs" % (d, len(pairs)), flush=True)
out = open(os.path.join(RES, "c1_screen_d%d.jsonl" % d), "w")
for k, (var, B, J) in enumerate(pairs):
    G, JJ = tensor_OK(B["G"], B["J"], J["G"], J["J"], K)
    ok = len(G) == 64 and pari.matdet(G) == 5 ** 32 and is_even(G)
    tag = "%s: %s(m=%s, %s) (x) %s(m=%s, %s)" % (var, B["kind"], B["m"], tuple(B["inv"][:2]), J["kind"], J["m"], tuple(J["inv"][:2]))
    if not ok:
        print("%s: NOT in the genus (rank %d, det %s, even %s)" % (tag, len(G), pari.factor(pari.matdet(G)), is_even(G)), flush=True); continue
    t0 = time.time(); nr, x = bkz_shortest(G, block=block, target=2, input_coords=True)   # no early stop
    Gi = [[int(G[a, b]) for b in range(64)] for a in range(64)]; x = [int(e) for e in x]
    n = sum(x[a] * Gi[a][b] * x[b] for a in range(64) for b in range(64)); assert n == nr
    split = B["inv"][0] * J["inv"][0] // 2
    print("%s: split norm %d, shortest found %d  %s  (%.0fs)" % (tag, split, n, "dead" if n <= 16 else "*** SURVIVOR ***", time.time() - t0), flush=True)
    rec = {"d": d, "variant": var, "B": [B["kind"], B["m"], B["inv"]], "J": [J["kind"], J["m"], J["inv"]], "norm": n, "x": x}
    if n > 16:
        save("c1_SURVIVOR_d%d_%d.json" % (d, k), [{"G": G, "J": JJ}])
    out.write(json.dumps(rec) + "\n"); out.flush()
