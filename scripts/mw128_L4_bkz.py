#!/usr/bin/env python3
"""Heuristic probe: BKZ on L_j = L cap pi^(j-1) L* (default j = 4) of MW128, via a scaled, rounded Cholesky
basis (fpylll).  Every short vector found is re-checked exactly on the integral Gram.  Reports the shortest norms
found, separately for vectors in pi L and outside pi L.  Usage: mw128_L4_bkz.py [j] [block] [tours] [seed]"""
import sys, os, json, time, math, random
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from etype.core import pari
from fpylll import IntegerMatrix, LLL, BKZ, GSO
from fpylll.algorithms.bkz2 import BKZReduction
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
j = int(sys.argv[1]) if len(sys.argv) > 1 else 4; blk = int(sys.argv[2]) if len(sys.argv) > 2 else 30
tours = int(sys.argv[3]) if len(sys.argv) > 3 else 8; seed = int(sys.argv[4]) if len(sys.argv) > 4 else 0
pari.allocatemem(2 * 10 ** 9)
G = pari(json.load(open(R + "/results/mw128_gram.json"))["G"]); P = pari(json.load(open(R + "/results/mw128_gens.json"))["phi"])
I = pari.matid(128); T = pari.mattranspose
def Lj(k):
    A = G * P ** (-k); d = pari.denominator(A)
    if d == 1: return I
    MM = pari.matconcat([I, T(A)]); dd = pari.denominator(MM)
    return T(pari.mathnf(MM * dd) / dd) ** -1
B = Lj(j - 1); assert pari.denominator(B) == 1
GB = T(B) * G * B
U = pari.qflllgram(GB, 1); B = B * U; GB = T(U) * GB * U
# random unimodular scramble for different seeds
rng = random.Random(seed)
if seed:
    S = pari.matid(128)
    for _ in range(400):
        a, b = rng.sample(range(128), 2); S[a, b] = S[a, b] + rng.choice([-1, 1])
    B = B * S; GB = T(S) * GB * S; U = pari.qflllgram(GB, 1); B = B * U; GB = T(U) * GB * U
n = 128; scale = 2 ** 24
Lc = pari.qfgaussred(GB) if False else None
# Cholesky in floating point via PARI (exact rational LDL would be huge); use mpmath-free float approach
import numpy as np
Gn = np.array([[float(GB[a, b]) for b in range(n)] for a in range(n)])
C = np.linalg.cholesky(Gn)          # Gn = C C^T ; rows of C are vectors with Gram Gn
A = IntegerMatrix.from_matrix([[int(round(scale * C[a, b])) for b in range(n)] for a in range(n)])
Uf = IntegerMatrix.identity(n)
t0 = time.time()
LLL.reduction(A, Uf)
bkz = BKZReduction(GSO.Mat(A, U=Uf)); bkz.M.update_gso()
best = {}
Phi = P
def record():
    for r in range(n):
        coef = pari.vector(n, [Uf[r, c] for c in range(n)])
        v = B * pari.mattranspose(coef)
        nv = int(T(v) * G * v)
        inpi = pari.denominator(P ** -1 * v) == 1
        key = "in_piL" if inpi else "not_in_piL"
        best[key] = min(best.get(key, 10 ** 9), nv)
for t in range(tours):
    bkz(BKZ.Param(blk, max_loops=1, flags=BKZ.MAX_LOOPS))
    record()
    print("tour %d (block %d): shortest norm in pi L: %s, outside pi L: %s  (%.0fs)" % (t + 1, blk, best.get("in_piL"), best.get("not_in_piL"), time.time() - t0), flush=True)
json.dump({"j": j, "block": blk, "tours": tours, "seed": seed, "best": best}, open(R + "/results/mw128_L%d_bkz_%d_%d.json" % (j, blk, seed), "w"))
