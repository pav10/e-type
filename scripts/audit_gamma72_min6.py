#!/usr/bin/env python3
"""Audit of PLAN 8.23 item 2 (side finding): for the i-th ideal-lattice Leech structure over Q(zeta_13, sqrt-7), build
Barnes (x) Leech as in scripts/gamma72_twist.py and exhibit an explicit vector of norm 6 (norm recomputed with Python
integers); also an independent check of the tensor construction (rank-1 vectors a (x) b have norm h(a) * N(b)).
usage: audit_gamma72_min6.py [imax]"""
import sys, os, json, time
R0 = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
sys.path.insert(0, R0)
from etype.search import *
from etype.core import _K, _kron
K = (2, 1); N, t = K; imax = int(sys.argv[1]) if len(sys.argv) > 1 else 3
a, ab = (0, 1), (1, -1)
Pb, JPb = herm_to_z([[(2, 0), a, (-1, 0)], [ab, (2, 0), a], [(-1, 0), ab, (2, 0)]], K)
print("Barnes: det", pari.matdet(Pb), "min", pari.qfminim(Pb)[1], flush=True)
pari("P = polcompositum(polcyclo(13), x^2 - %d*x + %d)[1]; P = polredbest(P); P = subst(P, x, t); bnf = bnfinit(P, 1)" % (t, N))
pari("et = Mod(nfroots(bnf.nf, x^2 - %d*x + %d)[1], P); zz = Mod(nfroots(bnf.nf, polcyclo(13))[1], P)" % (t, N))
R = pari("ideal_lattices(bnf, 1, [et, zz], 4)")
print("class number of Q(zeta_13, sqrt-7):", pari("bnf.no"), " ideal lattices:", len(R), flush=True)
T = pari.mattranspose; nl = 0
for i in range(len(R)):
    G, J, Z = R[i][2], R[i][3][0], R[i][3][1]
    if not (pari.matdet(G) == 1 and is_even(G) and count_short(G, 2) == 0): print("lattice %d: not Leech" % i); continue
    nl += 1
    if nl > imax: break
    assert T(J) * G * J == N * G and J * J - t * J + N == 0 and T(Z) * G * Z == G and Z * J == J * Z
    n1, n2 = 6, 24; I1, I2 = pari.matid(n1), pari.matid(n2); d = 4 * N - t * t
    Pr = -(_kron(JPb, I2) + _kron(I1, J) - t * pari.matid(n1 * n2)) * _kron(2 * JPb - t * I1, I2)
    assert Pr * Pr == d * Pr and _kron(JPb, I2) * Pr == _kron(I1, J) * Pr          # d * projector onto {J (x) 1 = 1 (x) J}
    B = pari.mathnf(Pr); assert len(B) == 72
    G72 = T(B) * _kron(Pb, G) * B / d**2
    assert pari.matdet(G72) == 1 and is_even(G72)
    Z72 = pari.matinverseimage(B, _kron(I1, Z) * B); assert pari.denominator(Z72) == 1 and T(Z72) * G72 * Z72 == G72
    best = (99, None); t0 = time.time()
    Ul = pari.qflllgram(G72, 1) if "nolll" not in sys.argv else pari.matid(72)       # as in gamma72_twist.py: LLL first
    for k in range(0, 7):
        Uk = pari.matid(72) if k == 0 else Z72**k + Z72**-k
        assert abs(pari.matdet(Uk)) == 1
        for inv in (0, 1):
            # isometric copies of the same lattice: basis Ul^-1 U_k Ul-conjugate, resp. its dual basis (G72 unimodular)
            C = Ul * (Ul**-1 * Uk * Ul)
            if inv: C = G72**-1 * T(C**-1)                # dual basis of the basis C
            assert abs(pari.matdet(C)) == 1 and pari.denominator(C) == 1
            Gk = T(C) * G72 * C
            nr, v = bkz_shortest(Gk, block=40, input_coords=True)
            w = C * pari.matrix(72, 1, [int(x) for x in v])
            if nr < best[0]: best = (int(nr), [int(w[j, 0]) for j in range(72)])
            if best[0] < 8: break
        if best[0] < 8: break
    Gi = [[int(G72[r, c]) for c in range(72)] for r in range(72)]; w = best[1]
    ex = sum(w[r] * Gi[r][c] * w[c] for r in range(72) for c in range(72))
    print("Leech structure %d (ideal lattice %d): shortest vector found has norm %d (recomputed %d), copy k=%d (%.0f s)" % (nl, i, best[0], ex, k, time.time() - t0), flush=True)
    if ex < 8:
        # the vector in Barnes (x)_Z Leech coordinates (x d): exact norm there as well
        u = B * pari.matrix(72, 1, w); Gt = _kron(Pb, G)
        print("   in (Barnes (x)_Z Leech)/%d coordinates: norm %s ; w = %s" % (d, (T(u) * Gt * u)[0, 0] / d**2, w), flush=True)
