#!/usr/bin/env python3
"""Checks used in PLAN 8.14: (1) the frame identity sum_b <tau_b v, v>^2 = 32 |v|^4 over the 4096 translation lifts;
(2) every translation fixes D_4 = (L cap pi^3 L* + pi L)/pi L pointwise."""
import sys, json, random; sys.path.insert(0, __import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)), '..'))
from etype.core import pari
import numpy as np
pari.allocatemem(2*10**9)
G = pari(json.load(open("results/mw128_gram.json"))["G"]); Mg = {k: pari(v) for k, v in json.load(open("results/mw128_gens.json")).items()}
I = pari.matid(128); T = pari.mattranspose
toN = lambda X: np.array([[int(X[i, j]) for j in range(128)] for i in range(128)], dtype=np.int64)
Gn = toN(G); Tr = [toN(Mg["tr%d" % i]) for i in range(12)]; Pn = toN(Mg["phi"])
rng = random.Random(3)
for trial in range(3):
    v = np.array([rng.randrange(-2, 3) for _ in range(128)], dtype=np.int64)
    h = int(v @ Gn @ v)
    vs = [v]
    for i in range(12): vs = vs + [Tr[i] @ w for w in vs]       # one lift per translation (4096)
    c = np.array([int(w @ Gn @ v) for w in vs], dtype=object)
    print("h = %d: sum_b c_b^2 / h^2 = %s   (prediction 32)" % (h, sum(c*c) / h**2))
# translations act trivially on D_4 = (L_4 + pi L)/pi L ?
P = Mg["phi"]
A = G * P**(-3); MM = pari.matconcat([I, T(A)]); dd = pari.denominator(MM); B4 = T(pari.mathnf(MM*dd)/dd)**-1
ok = True
for i in range(12):
    X = (Mg["tr%d" % i] - I) * B4               # (tau - 1) L_4  should lie in pi L
    if pari.denominator(P**-1 * X) != 1: ok = False
print("every translation fixes D_4 pointwise mod pi L:", ok)
