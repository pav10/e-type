#!/usr/bin/env python3
"""Test sublattices L = {x in Gamma72 : W.G.x = 0 mod p} for invariant totally isotropic W < Gamma72/p (rows of W),
L^* = Gamma72 + (1/p) lift(W).  For each candidate: upper bounds for min(L) and min(N), N = lift(W) + p Gamma72
(min L^* = min(N)/p^2), by LLL + progressive BKZ (blocks 20, 30, 40; block 50 on 6 rerandomised bases before a candidate is kept); a pool of short vectors of Gamma72 (norm <= 16, collected from earlier
candidates) is tested for membership in L first.  Candidates with min(L) bound >= 14 are re-run on random unimodular
base changes with a larger block and saved.
usage: g72sub_test.py candfile [block] [part] [nparts]      output: candfile.res<part> (one JSON line per candidate)"""
import sys, os, json, random, time
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from etype.core import pari, bkz_shortest
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
Gl = json.load(open(os.path.join(ROOT, "results", "gamma72_structure.json")))["G"]
Gn = np.array(Gl, dtype=np.int64); n = 72
pm = lambda M: pari.matrix(len(M), len(M[0]), [int(c) for r in M for c in r])
Gp_ = pm(Gl)
def lattices(W, p):
    """W: d x 72 integer rows.  Returns bases (columns) BL of L and BN of N = lift(W) + pM."""
    A = (np.array(W, dtype=np.int64) @ Gn) % p
    K = pari.matkermod(pm(A.tolist()), p)
    BL = pari.mathnfmodid(K, p)
    BN = pari.mathnfmodid(pari.mattranspose(pm(W)), p)
    assert len(BL) == n and len(BN) == n
    return BL, BN
def shortest(B, block, tries=1, seed=0, target=None):
    """BKZ upper bound for the minimum of the lattice with basis B (columns, in Gamma72 coordinates); progressive blocks
    20, 30, ... up to `block`, on `tries` bases (the first as given, the others after random unimodular changes);
    stops as soon as a vector of norm <= target is found.  Returns (norm, vector in Gamma72 coordinates)."""
    G = pari.mattranspose(B) * Gp_ * B; best = None; rg = random.Random(seed)
    for k in range(tries):
        U = pari.matid(n)
        if k > 0:
            Un = np.eye(n, dtype=object)
            for _ in range(4 * n):
                i, j = rg.sample(range(n), 2); Un[:, j] = Un[:, j] + rg.choice((-1, 1)) * Un[:, i]
            U = pm(Un.tolist())
        nr, x = bkz_shortest(pari.mattranspose(U) * G * U, block=block, loops=4, input_coords=True, target=target)
        v = B * U * pari.matrix(n, 1, [int(c) for c in x])
        v = [int(v[i, 0]) for i in range(n)]
        assert int(np.array(v) @ Gn @ np.array(v)) == nr
        if best is None or nr < best[0]: best = (int(nr), v)
        if target is not None and best[0] <= target: break
    return best
if __name__ == "__main__":
    fn = sys.argv[1]; block = int(sys.argv[2]) if len(sys.argv) > 2 else 40
    part = int(sys.argv[3]) if len(sys.argv) > 3 else 0; nparts = int(sys.argv[4]) if len(sys.argv) > 4 else 1
    out = open(fn + ".res%d" % part, "a"); pool = []; nline = 0; hits = 0
    done = set()
    if os.path.exists(fn + ".res%d" % part):
        for l in open(fn + ".res%d" % part):
            try: done.add(json.loads(l)["i"])
            except Exception: pass
    for li, line in enumerate(open(fn)):
        if li % nparts != part or li in done: continue
        lab, p, d, flat = line.split(); p = int(p); d = int(d)
        W = np.array([int(c) for c in flat.split(",")], dtype=np.int64).reshape(d, n)
        A = (W @ Gn) % p
        assert not ((A @ W.T) % p).any(), "W not totally isotropic"
        t0 = time.time(); rec = {"i": li, "label": lab, "p": p, "d": d}
        ph = [v for v in pool if not ((A @ v) % p).any()]
        if ph:
            hits += 1; mL = int(min(int(v @ Gn @ v) for v in ph)); rec["pool"] = True
        else:
            BL, BN = lattices(W, p)
            mL, v = shortest(BL, block, target=12)
            if mL >= 14:
                mL, v = min(shortest(BL, 50, tries=6, seed=li, target=12), (mL, v))
            if mL <= 16: pool.append(np.array(v, dtype=np.int64))
        BL, BN = lattices(W, p)
        mN, w = shortest(BN, block)
        rec.update({"minL": mL, "minN": mN, "product": mL * mN / p**2, "sec": round(time.time() - t0, 1)})
        if mL >= 14:
            rec["W"] = W.tolist()
            json.dump(rec, open(os.path.join(ROOT, "results", "g72sub_CANDIDATE_%s_%d.json" % (lab, li)), "w"))
            print("CANDIDATE with min(L) bound", mL, rec["label"], flush=True)
        out.write(json.dumps({k: v for k, v in rec.items() if k != "W"}) + "\n"); out.flush(); nline += 1
    print("done", nline, "pool hits", hits)
