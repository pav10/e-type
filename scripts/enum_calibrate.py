#!/usr/bin/env python3
"""Route A, step A2 (research/rank84-rank96/PLAN_nonEtype.md): cost of rigorous enumeration in the 5-modular genus,
rank 64, det 5^32, to norms 6, 8, 10 (design T needs norm 10 with the norm-18 count, or norm 8 with counts 18-22).

Lattice: 8 copies of A4 ⊕ √5·A4* (even, 5-modular, rank 8), randomised by random even 2-neighbour steps (which stay in
the genus: L' = {x in L : (x,v) even} + Z v/2 with (v,v) = 0 mod 8, v not in 2L), then BKZ.  Enumeration: fpylll
Enumeration (exact pruning-free, i.e. rigorous) of all vectors with norm <= R, timed.  A genus member near the Gaussian
heuristic (GH^2 = 8.4) is the worst case for an extremal lattice of minimum 18 (it has no vectors below 18, but the tree
size is governed by the Gram-Schmidt profile, which BKZ makes similar).
Usage: python3 scripts/enum_calibrate.py [steps=200] [bkz=20] [norms=6,8,10] [seed]"""
import sys, time, random, json, os
import numpy as np
from fpylll import IntegerMatrix, LLL, BKZ, GSO, Enumeration, EnumerationError
from fpylll.algorithms.bkz2 import BKZReduction
from fpylll import BKZ as BKZp
import cypari2
pari = cypari2.Pari(); pari.allocatemem(2 * 10**9)

def neighbour(G, rng):
    """random 2-neighbour of the even lattice with Gram G (pari); returns Gram of a basis of the neighbour"""
    n = int(pari.matsize(G)[0])
    while True:
        v = pari.matrix(n, 1, [rng.randint(-1, 1) for _ in range(n)])
        if all(int(v[i, 0]) % 2 == 0 for i in range(n)): continue
        q = int((v.mattranspose() * G * v)[0, 0])
        if q % 8 == 0: break
        # adjust v by 2w to get norm 0 mod 8: try a few
    # sublattice {x : (x, v) even} has index 2; basis via kernel mod 2
    row = [int((G * v)[i, 0]) % 2 for i in range(n)]
    if not any(row): return None                                   # v in 2L^#: skip
    K = pari.matkermod(pari.matrix(1, n, row), 2)                  # n x (n-1) mod-2 kernel
    B = pari.matconcat([pari.lift(K), 2 * pari.matid(n)])
    B = pari.mathnf(B)                                             # basis of the index-2 sublattice
    B = pari.mathnf(pari.matconcat([2 * B, v])) / 2
    Gn = B.mattranspose() * G * B
    assert pari.denominator(Gn) == 1 and all(int(Gn[i, i]) % 2 == 0 for i in range(n))
    return Gn

def to_basis(G):
    """integer basis matrix (rows) with Gram ~ G is not available in general; work with the Gram via Cholesky in fpylll:
    use the LLL-reduced Gram and embed with a scaled integer Cholesky factor (exactness: enumeration on Gram directly)."""
    raise NotImplementedError

def main():
    steps = int(sys.argv[1]) if len(sys.argv) > 1 else 200
    bkz = int(sys.argv[2]) if len(sys.argv) > 2 else 20
    norms = [int(x) for x in (sys.argv[3] if len(sys.argv) > 3 else "6,8,10").split(",")]
    seed = int(sys.argv[4]) if len(sys.argv) > 4 else 1
    rng = random.Random(seed)
    n = 64; b = pari("[2,1;1,3]")
    G = pari.matconcat(pari.matdiagonal([b] * 32)) if False else None
    A4 = pari("[2,-1,0,0;-1,2,-1,0;0,-1,2,-1;0,0,-1,2]"); A4d = 5 * A4**-1          # A4 ⊕ √5 A4*: even, 5-modular
    blk = pari.matconcat(pari.matdiagonal([A4, A4d]))
    G = pari.matrix(n, n, [0] * (n * n))
    for k in range(8):
        for i in range(8):
            for j in range(8): G[8*k+i, 8*k+j] = blk[i, j]
    t0 = time.time(); done = 0
    while done < steps:
        Gn = neighbour(G, rng)
        if Gn is None: continue
        R = pari.qflllgram(Gn); G = R.mattranspose() * Gn * R; done += 1
    assert int(pari.matdet(G)) == 5**32
    print(f"randomised by {steps} 2-neighbour steps ({time.time()-t0:.0f}s); LLL diag min {min(int(G[i,i]) for i in range(n))}", flush=True)
    # fpylll works on integer bases: use the Gram matrix through an exact integer basis of a scaled copy
    # (L ⊗ Z[1/?] not available) -> embed: basis rows = integer matrix B with B B^T = c·G is not available either,
    # so use fpylll's Gram-matrix interface (IntegerMatrix of the Gram, GSO with flags=GSO.INT_GRAM).
    A = IntegerMatrix.from_matrix([[int(G[i, j]) for j in range(n)] for i in range(n)])
    M = GSO.Mat(A, gram=True, float_type="mpfr" if False else "double")
    M.update_gso()
    L = LLL.Reduction(M); L()
    t0 = time.time()
    par = BKZp.Param(block_size=bkz, max_loops=8, flags=BKZp.MAX_LOOPS)
    BKZReduction(M)(par) if False else None
    try:
        from fpylll.algorithms.bkz2 import BKZReduction as B2
        B2(M)(par)
    except Exception as e:
        print("BKZ2 on Gram failed:", e, flush=True)
    M.update_gso()
    r = [M.get_r(i, i) for i in range(n)]
    print(f"BKZ-{bkz} done ({time.time()-t0:.0f}s); b1^2 = {r[0]:.2f}; log-profile slope {(np.log(r[0])-np.log(r[-1]))/(n-1):.4f}", flush=True)
    out = {}
    for R2 in norms:
        E = Enumeration(M, nr_solutions=10**7)
        t0 = time.time()
        try:
            sols = E.enumerate(0, n, R2 + 0.01, 0)
            cnt = len(sols)
        except EnumerationError:
            cnt = 0
        dt = time.time() - t0
        out[R2] = dict(seconds=dt, solutions=cnt)
        print(f"  rigorous enumeration to norm {R2}: {cnt} vectors (up to sign), {dt:.1f}s", flush=True)
    os.makedirs("results", exist_ok=True)
    f = "results/enum_calibrate.json"; res = json.load(open(f)) if os.path.exists(f) else {}
    res[f"steps{steps}_bkz{bkz}_seed{seed}"] = out
    json.dump(res, open(f, "w"), indent=1)

if __name__ == "__main__":
    main()

def node_estimate(r, R2):
    """Gaussian-heuristic number of enumeration nodes (both signs) for squared radius R2 and GSO norms r[0..n-1]"""
    import math
    n = len(r); tot = 0.0; per = []
    for k in range(1, n + 1):                       # level k: projections onto last k GS vectors
        logv = (k / 2) * math.log(math.pi * R2) - math.lgamma(k / 2 + 1) - 0.5 * sum(math.log(x) for x in r[n - k:])
        per.append(logv); tot += math.exp(logv)
    return tot, max(per) / math.log(10)
