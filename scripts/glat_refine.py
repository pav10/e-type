#!/usr/bin/env python3
"""Sharpen the upper bound for min(L) min(L^*) of one twist: stronger BKZ on several isometric copies of L and of L^*
(random unimodular changes of basis), since BKZ on a single basis can miss the shortest vectors (PLAN 8.23).
usage: glat_refine.py name block copies a_0 a_1 ..."""
import sys, json, os, random
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from etype.core import pari, bkz_shortest
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
name, block, copies = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]); c = [int(x) for x in sys.argv[4:]]
P = json.load(open(R + "/results/glat_%s_prep.json" % name)); n = P["n"]
G = sum(ci * pari.matrix(n, n, [x for r in g for x in r]) for ci, g in zip(c, P["grams"])); G = G / pari.content(G)
if any(int(G[i, i]) % 2 for i in range(n)): G = 2 * G
Gi = G**-1; lev = pari.denominator(Gi); Gd = lev * Gi; cd = pari.content(Gd); Gd = Gd / cd
if any(int(Gd[i, i]) % 2 for i in range(n)): Gd = 2 * Gd; cd = cd / 2
rng = random.Random(0)
def best(M):
    b = 10**9
    for k in range(copies):
        U = pari.matid(n)
        if k:
            for _ in range(4 * n):
                i, j = rng.sample(range(n), 2); E = pari.matid(n); E[i, j] = rng.choice((-1, 1)); U = U * E
        b = min(b, int(bkz_shortest(pari.mattranspose(U) * M * U, block=block)[0]))
    return b
m1, m2 = best(G), best(Gd)
print("%s a = %s: min <= %d, dual min (scaled) <= %d, product <= %.3f" % (name, c, m1, m2, m1 * m2 * float(cd) / float(lev)), flush=True)
