#!/usr/bin/env python3
"""Audit: how reliable is "BKZ-40 on a few isometric copies finds no vector of norm 6"?  For the three Leech structures
of scripts/audit_gamma72_min6.py (1, 2 have minimum 6 by explicit vectors) count how many of `ntry` random isometric
copies (random unimodular base change, then bkz_shortest block 40) reveal a norm-6 vector.
usage: audit_gamma72_hitrate.py ntry"""
import sys, os, random, time
R0 = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
sys.path.insert(0, R0)
from etype.search import *
from etype.core import _K, _kron
K = (2, 1); N, t = K; ntry = int(sys.argv[1]); T = pari.mattranspose
a, ab = (0, 1), (1, -1)
Pb, JPb = herm_to_z([[(2, 0), a, (-1, 0)], [ab, (2, 0), a], [(-1, 0), ab, (2, 0)]], K)
pari("P = polcompositum(polcyclo(13), x^2 - %d*x + %d)[1]; P = polredbest(P); P = subst(P, x, t); bnf = bnfinit(P, 1)" % (t, N))
pari("et = Mod(nfroots(bnf.nf, x^2 - %d*x + %d)[1], P); zz = Mod(nfroots(bnf.nf, polcyclo(13))[1], P)" % (t, N))
R = pari("ideal_lattices(bnf, 1, [et, zz], 4)")
rng = random.Random(5)
def randuni(n, steps=300):
    C = [[int(i == j) for j in range(n)] for i in range(n)]
    for _ in range(steps):
        i, j = rng.sample(range(n), 2); c = rng.choice((-1, 1))
        for r in range(n): C[r][i] += c * C[r][j]
    return pari.matrix(n, n, [x for r in C for x in r])
for i in range(3):
    G, J, Z = R[i][2], R[i][3][0], R[i][3][1]
    I1, I2 = pari.matid(6), pari.matid(24); d = 4 * N - t * t
    Pr = -(_kron(JPb, I2) + _kron(I1, J) - t * pari.matid(144)) * _kron(2 * JPb - t * I1, I2)
    B = pari.mathnf(Pr); G72 = T(B) * _kron(Pb, G) * B / d**2
    hits = []; t0 = time.time()
    for k in range(ntry):
        C = randuni(72); nr = int(bkz_shortest(T(C) * G72 * C, block=40)[0]); hits.append(nr)
    print("structure %d: shortest norms found on %d random copies: %s  (%.0f s)" % (i + 1, ntry, hits, time.time() - t0), flush=True)
