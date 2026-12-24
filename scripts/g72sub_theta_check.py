#!/usr/bin/env python3
"""Necessary condition for Gamma72 to be the unimodular overlattice of a level-5 target L (PLAN 8.26; theta series
unique for (k; m, m') = (34; 18, 20) and (32; 18, 20)):  L < Gamma72 < L^* forces, coefficientwise,
    a_L(norm 2j) <= a_Gamma72(norm 2j)   and   a_Gamma72(norm 2j) <= a_{L^*}(norm 2j) = b_{L'}(norm 10j).
More generally any even unimodular M between L and L^* has theta_M = theta_Gamma72 + x D E4^6 + y D^2 E4^3 (x = number
of norm-4 vectors, ...), so the same test is run for M with min 4 or 6 as an LP-free scan over (x, y) is not needed
here: we only report the Gamma72 case and the slack."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import theta_targets72 as TT
from fractions import Fraction as Fr
pari = TT.pari
p = 5; S = TT.Space(p, 72, 0, verbose=False); T = S.T
pari("default(seriesprecision, %d)" % (T + 2))
pari("E4 = 1 + 240*sum(n=1,%d, sigma(n,3)*q^n) + O(q^%d); D = q*eta(q)^24" % (T, T + 1))
pari("B = [E4^9, E4^6*D, E4^3*D^2, D^3]; M = matrix(3,3,i,j, polcoeff(B[j+1], i)); r = vector(3,i, -polcoeff(B[1], i))~; c = matsolve(M, r); TH = B[1] + sum(j=1,3,c[j]*B[j+1])")
g = [int(pari("polcoeff(TH,%d)" % j)) for j in range(T)]
assert g[4] == 6218175600
for k, m, mp in ((34, 18, 20), (32, 18, 20)):
    C = S.rows(k); ja, jb = m // 2, mp // 2
    idx = list(range(ja)) + [T + j for j in range(jb)]
    E = pari.matrix(len(idx), len(C), [C[c][i] for i in idx for c in range(len(C))])
    h = pari.matrix(len(idx), 1, [1 if i in (0, T) else 0 for i in idx])[0]
    c0 = pari.matinverseimage(E, h); assert len(c0) > 0 and len(pari.matker(E)) == 0
    ab = C * c0; a = [TT.fr(ab[j]) for j in range(T)]; b = [TT.fr(ab[T + j]) for j in range(T)]
    print("k=%d: kiss(L) = %s, kiss(L') = %s" % (k, a[ja], b[jb]))
    bad1 = [(2 * j, int(a[j]), g[j]) for j in range(T) if a[j] > g[j]]
    bad2 = [(2 * j, g[j], int(b[5 * j])) for j in range(1, T // 5) if b[5 * j] < g[j]]
    print("   theta_L <= theta_Gamma72 violated at norms:", bad1[:5] or "none (checked norms < %d)" % (2 * T))
    print("   theta_Gamma72 <= theta_L* violated at norms:", bad2[:5] or "none (checked norms < %d)" % (2 * (T // 5)))
    print("   L^*: norm 4: %s, norm 6: %s, norm 8: %s (Gamma72 has %d), norm 10: %s (Gamma72 %d)" % (b[10], b[15], b[20], g[4], b[25], g[5]))
    print("   L: norm 18: %s (Gamma72 %d; ratio %.3g, 5^-%d = %.3g)" % (a[9], g[9], float(a[9]) / g[9], k // 2, 5.0 ** (-(k // 2))))
    # general unimodular M with x vectors of norm 4, y of norm 6: theta_M = TH + x*F1 + y*F2 (F1 = D E4^6 + ..., normalised)
