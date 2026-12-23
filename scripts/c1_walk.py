#!/usr/bin/env python3
"""Campaign C1(a): look for extremal 5-modular lattices of rank 16 (min 6) WITH an O_K-structure by a guided
Kneser-neighbour walk in the Hermitian genus of a rank-16 block of results/c1_blocks_d<d>.json (min 4).
Objective: number of vectors of norm <= 4 (0 = min 6).  Annealed acceptance.  Lattices with min 6 are saved
to results/c1_N16_d<d>.json, deduplicated by (kissing at 6, count at 8).
usage: c1_walk.py d [steps] [seed]"""
import sys, os, json, time, math, random
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from etype.search import *
d = int(sys.argv[1]); steps = int(sys.argv[2]) if len(sys.argv) > 2 else 3000; seed = int(sys.argv[3]) if len(sys.argv) > 3 else 0
K = ((d + 1) // 4, 1) if d % 4 == 3 else (d // 4, 0)
random.seed(seed)
starts = [b for b in load("c1_blocks_d%d.json" % d) if b["kind"] == "B16" and b["inv"][0] >= 4]
assert starts, "no rank-16 block"
G, J = starts[seed % len(starts)]["G"], starts[seed % len(starts)]["J"]
prs = split_primes(K, 40)[:6]
def score(G): return int(count_short(G, 4))
cur = score(G); found = {}; T = float(os.environ.get("T0", 6.0)); t0 = time.time(); best = cur
out = os.path.join(RES, "c1_N16_d%d_s%d.json" % (d, seed))
for it in range(steps):
    try:
        r = neighbour(G, J, K, random_vec(16), random.choice(prs), scale=d)
    except AssertionError:
        r = neighbour(G, J, K, random_vec(16), random.choice(prs), scale=5 * d)
    if r is None: continue
    s = score(r[0])
    if s <= cur or random.random() < math.exp(-(s - cur) / T):
        G, J = r; cur = s
        if s < best:
            best = s; print("step %d: %d vectors of norm <= 4  (%.0fs)" % (it, s, time.time() - t0), flush=True)
        if s == 0:
            assert pari.matdet(G) == 5 ** 8 and is_even(G) and is_structure(G, J, K)
            key = (int(count_short(G, 6)), int(count_short(G, 8)))
            if key not in found:
                found[key] = (G, J)
                print("  *** min 6, (count 6, count 8) = %s; %d distinct so far" % (key, len(found)), flush=True)
                save(os.path.basename(out), [{"kind": "N16", "m": "walk", "inv": [6, key[0], key[1]], "G": g, "J": j} for (g, j) in found.values()])
    T = max(float(os.environ.get("TMIN", 1.0)), T * 0.999)
print("done: best %d, %d lattices of min 6" % (best, len(found)))
