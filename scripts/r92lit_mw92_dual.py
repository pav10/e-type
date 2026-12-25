#!/usr/bin/env python3
"""Short vectors in the dual of MW92 (upper bound for min L^*).

Input results/r92lit_mw92_gram.json (r92lit_mw92_build.py).  D = 47 G^{-1} is the Gram matrix of sqrt(47) L^* in the
dual basis (integral since L^*/L = (Z/47)^14).  LLL + BKZ (fpylll) on a floating Cholesky embedding; every reported
vector is re-checked exactly: u^T D u is computed in PARI with integers.  Saves results/r92lit_mw92_dual.json.
usage: r92lit_mw92_dual.py [max block size, default 40]
"""
import sys, os, json, time
import cypari2
from fpylll import IntegerMatrix, LLL, BKZ, GSO
from fpylll.algorithms.bkz2 import BKZReduction

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
pari = cypari2.Pari(); pari.allocatemem(2 * 10 ** 9)

def main():
    bmax = int(sys.argv[1]) if len(sys.argv) > 1 else 40
    d = json.load(open(os.path.join(ROOT, "results", "r92lit_mw92_gram.json")))
    pari("G = %s; D = 47 * G^-1" % d["G"])
    assert int(pari("denominator(D)")) == 1
    print("D integral; D even:", bool(pari("vecsum(vector(92, i, D[i,i] % 2)) == 0")), flush=True)
    pari("C = qfgaussred(D); Bf = matrix(92, 92, i, j, sqrt(C[i,i]) * if (i == j, 1, if (i < j, C[i,j], 0)))")
    n = 92
    B = [[int(pari("round(Bf[%d,%d] * 2^40)" % (i + 1, j + 1))) for i in range(n)] for j in range(n)]
    A = IntegerMatrix.from_matrix(B); U = IntegerMatrix.identity(n)
    M = GSO.Mat(A, U=U); M.update_gso(); LLL.Reduction(M)()
    best = None
    for bs in [b for b in (20, 30, 40, 44, 48) if b <= bmax]:
        t = time.time()
        BKZReduction(M)(BKZ.Param(block_size=bs, max_loops=6, flags=BKZ.AUTO_ABORT | BKZ.MAX_LOOPS))
        cand = []
        for i in range(n):
            u = [int(U[i][j]) for j in range(n)]
            cand.append((int(pari("(%s) * D * (%s)~" % (u, u))), u))
        cand.sort()
        best = cand
        print("BKZ-%d (%.0fs): exact 47*|v|^2 of the shortest basis vectors: %s" % (bs, time.time() - t, [c[0] for c in cand[:8]]), flush=True)
    e, u = best[0]
    print("best: |v|^2 = %d/47 = %.4f; min L * |v|^2 = 16*%d/47 = %.3f" % (e, e / 47, e, 16 * e / 47))
    json.dump({"note": "u = coordinates in the dual basis of the Gram in r92lit_mw92_gram.json; |v|^2 = u^T G^-1 u",
               "norm_times_47": e, "u": u, "next": [c[0] for c in best[1:10]]},
              open(os.path.join(ROOT, "results", "r92lit_mw92_dual.json"), "w"))

if __name__ == "__main__":
    main()
