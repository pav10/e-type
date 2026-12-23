#!/usr/bin/env python3
"""Harder attack on the rank-64 pairs of scripts/c1d.py whose BKZ-60 result was 16: rebuild each from
results/c1d_blocks_d<d>.json, check the genus, test 5-modularity (L isometric to sqrt5 * dual: skipped unless
MODULAR=1), then BKZ-`block` on R re-randomised bases looking for norm <= 14.
usage: c1d_near.py d [block] [R]"""
import sys, os, json, time, random
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from etype.search import *
d = int(sys.argv[1]); block = int(sys.argv[2]) if len(sys.argv) > 2 else 64; R = int(sys.argv[3]) if len(sys.argv) > 3 else 4
K = ((d + 1) // 4, 1) if d % 4 == 3 else (d // 4, 0)
bl = load("c1d_blocks_d%d.json" % d)
E = {b["name"]: b for b in bl if b["kind"] == "E"}; Jn = {(b["name"], tuple(b["inv"])): b for b in bl if b["kind"] == "J"}
recs = [json.loads(l) for l in open(os.path.join(RES, "c1d_d%d.jsonl" % d))]
near = [r for r in recs if r["norm"] == 16 or os.environ.get("ALL")]
print("d = %d: %d pairs with BKZ-60 result 16" % (d, len(near)), flush=True)
def rerand(n, seed):
    rng = random.Random(seed); U = pari.matid(n)
    for _ in range(4 * n):
        a, b = rng.sample(range(n), 2); Em = pari.matid(n); Em[a, b] = rng.choice((-1, 1)); U = U * Em
    return U
out = open(os.path.join(RES, "c1d_near_d%d.jsonl" % d), "w")
for r in near:
    e = E[r["E"]]; j = Jn[(r["J"][0], tuple(r["J"][1]))]
    L, JL = tensor_OK(e["G"], e["J"], j["G"], j["J"], K)
    assert len(L) == 64 and pari.matdet(L) == 5 ** 32 and is_even(L)
    lev = int(pari.denominator(L ** -1))
    best = 10 ** 9; bx = None; t0 = time.time()
    for k in range(R):
        U = pari.matid(64) if k == 0 else rerand(64, 7919 * k + d)
        nr, x = bkz_shortest(pari.mattranspose(U) * L * U, block=block, target=int(os.environ.get("TARGET", 14)), input_coords=True)
        if nr < best:
            xv = U * pari.matrix(64, 1, x); n = int((pari.mattranspose(xv) * L * xv)[0, 0]); assert n == nr
            best = n; bx = [int(xv[a, 0]) for a in range(64)]
        if best <= int(os.environ.get('TARGET', 14)): break
    print("%s (x) %s %s: level %d, best after BKZ-%d x %d: %d  (%.0fs)  %s" % (r["E"], r["J"][0], tuple(r["J"][1]), lev, block, k + 1, best,
          time.time() - t0, "dead (<= 14)" if best <= 14 else "*** still 16 ***"), flush=True)
    out.write(json.dumps({"d": d, "E": r["E"], "J": r["J"], "best": best, "x": bx}) + "\n"); out.flush()
    if best > 14: save("c1d_MIN16_d%d_%d.json" % (d, near.index(r)), [{"G": L, "J": JL, "E": r["E"], "Jname": str(r["J"])}])
