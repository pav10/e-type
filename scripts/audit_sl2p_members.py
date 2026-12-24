#!/usr/bin/env python3
"""Audit: explicit short vectors in SL2(p) family members, norms recomputed with plain Python integers.
usage: audit_sl2p_members.py"""
import sys, json, os
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
sys.path.insert(0, R)
from etype.core import pari, bkz_shortest
def member(B1, B2, x, y):
    n = len(B1); G = [[x * B1[i][j] + y * B2[i][j] for j in range(n)] for i in range(n)]
    from math import gcd; from functools import reduce
    c = reduce(gcd, (abs(v) for r in G for v in r)); return [[v // c for v in r] for r in G], c
def norm(G, v): return sum(v[i] * G[i][j] * v[j] for i in range(len(G)) for j in range(len(G)))
def P(G): n = len(G); return pari.matrix(n, n, [x for r in G for x in r])
# p = 37
C = json.load(open(R + "/results/sl2_37_classes.json"))["classes"]
for k, (x, y) in ((0, (43, -12)), (1, (43, -12))):
    G, c = member(C[k]["B1"], C[k]["B2"], x, y); Gp = P(G)
    assert all(G[i][j] == G[j][i] for i in range(72) for j in range(72))
    det = pari.matdet(Gp); even = all(G[i][i] % 2 == 0 for i in range(72))
    lev = pari.denominator(Gp**-1)
    nr, v = bkz_shortest(Gp, block=30, input_coords=True) if "input_coords" in bkz_shortest.__code__.co_varnames else bkz_shortest(Gp, block=30)
    v = [int(t) for t in v]
    print("p=37 class %d a=%d%+d*omega: content %d det %s level %s even %s; BKZ vector norm %d; exact recomputed norm %d" % (k + 1, x, y, c, pari.factor(det), lev, even, nr, norm(G, v)))
    print("   v =", v)
    if k == 1:   # 3-modular?  compare short-vector data of L and sqrt(3) L^*  (necessary conditions only)
        Gd = 3 * Gp**-1; print("   3 G^-1 integral:", pari.denominator(Gd) == 1, " even:", all(int(Gd[i, i]) % 2 == 0 for i in range(72)), " det", pari.factor(pari.matdet(Gd)))
# p = 13: exact
D = json.load(open(R + "/results/sl2_13_lattice.json"))
C13 = json.load(open(R + "/results/sl2_13_classes.json"))["classes"]
F = json.load(open(R + "/results/sl2_13_family_N40.json"))
for r in F["rows"]:
    G, c = member(D["B1"], D["B2"], r["x"], r["y"]); Gp = P(G)
    U = pari.qflllgram(Gp, 1); Gl = pari.mattranspose(U) * Gp * U
    m = pari.qfminim(Gl, None, 0, 2); mn = int(m[1]) if False else int(pari.qfminim(Gl)[1])
    Gi = Gp**-1; lev = pari.denominator(Gi); Gd = lev * Gi; cd = pari.content(Gd); Gd = Gd / cd
    Ud = pari.qflllgram(Gd, 1); md = int(pari.qfminim(pari.mattranspose(Ud) * Gd * Ud)[1])
    print("p=13 a=%d%+d*omega N=%d det %s even %s min %d  dual min %d*%s/%s  product %.3f  (stored %.3f)" % (r["x"], r["y"], r["N"], pari.factor(pari.matdet(Gp)), all(G[i][i] % 2 == 0 for i in range(24)), mn, md, cd, lev, mn * md * float(cd) / float(lev), r["product"]))
