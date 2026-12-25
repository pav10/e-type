#!/usr/bin/env python3
"""Probe one twist L_a = (M_k, x B1 + y B2) of the SL2(41)-lattices (results/r80g_sl2_41_classes.json, class k) with
stronger reduction: BKZ with increasing block size on several random unimodular re-bases of L and of L* (Gram scaled as in
scripts/r80g_sl2p_family.py).  All norms are exact (upper bounds for the minima).  Saves the Grams of L and L* and the
shortest vectors found to <SCR>/s41/probe_c<k>_<x>_<y>.json.   usage: r80g_sl41_probe.py k x y block ntries"""
import sys, os, json, time, random
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from etype.core import pari, bkz_shortest
from fractions import Fraction as Fr
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
SCR = "/tmp/claude-0/s/163932664219/scratchpad/agentN/s41"
k, x, y, block, ntries = map(int, sys.argv[1:6])
D = json.load(open(R + "/results/r80g_sl2_41_classes.json"))["classes"][k - 1]; n = len(D["B1"])
B1 = pari.matrix(n, n, [c for r in D["B1"] for c in r]); B2 = pari.matrix(n, n, [c for r in D["B2"] for c in r])
G = x * B1 + y * B2; G = G / pari.content(G)
if any(int(G[i, i]) % 2 for i in range(n)): G = 2 * G
Gi = G ** -1; lev = pari.denominator(Gi); Gd = lev * Gi; cd = pari.content(Gd); Gd = Gd / cd
if any(int(Gd[i, i]) % 2 for i in range(n)): Gd = 2 * Gd; cd = cd / 2
scale = Fr(int(pari.numerator(cd)), int(pari.denominator(cd))) / int(lev)      # min L* = scale * min(Gd)
print("det G =", pari.factor(pari.matdet(G)), " dual scale", scale, flush=True)
rng = random.Random(7)
def rand_unimod(n):
    # product of a random upper and lower unitriangular matrix with small entries
    U = pari.matid(n); L = pari.matid(n)
    for i in range(n):
        for j in range(i + 1, n):
            if rng.random() < 0.08: U[i, j] = rng.choice([-1, 1])
            if rng.random() < 0.08: L[j, i] = rng.choice([-1, 1])
    return U * L
best = {}
t0 = time.time()
for which, Gm in (("L", G), ("D", Gd)):
    b = None
    for t in range(ntries):
        V = pari.matid(n) if t == 0 else rand_unimod(n)
        Gt = pari.mattranspose(V) * Gm * V
        nr, c = bkz_shortest(Gt, block=block, input_coords=True)
        xin = V * pari.matrix(n, 1, c)
        nr2 = int((pari.mattranspose(xin) * Gm * xin)[0, 0]); assert nr2 == nr
        if b is None or nr < b[0]: b = (nr, [int(xin[i, 0]) for i in range(n)])
        print("  %s try %d: %d   (best %d)  %.0fs" % (which, t, nr, b[0], time.time() - t0), flush=True)
    best[which] = b
prod = best["L"][0] * best["D"][0] * scale
print("min L <= %d, min L* <= %s, product <= %.3f" % (best["L"][0], best["D"][0] * scale, float(prod)), flush=True)
json.dump({"class": k, "x": x, "y": y, "G": [[int(G[i, j]) for j in range(n)] for i in range(n)],
           "Gd": [[int(Gd[i, j]) for j in range(n)] for i in range(n)], "dual_scale": str(scale),
           "vL": best["L"], "vD": best["D"], "product_ub": float(prod)}, open(SCR + "/probe_c%d_%d_%d.json" % (k, x, y), "w"))
