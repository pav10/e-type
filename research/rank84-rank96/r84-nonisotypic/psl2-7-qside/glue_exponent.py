"""Theorem E2 check (PLAN_nonEtype §1): for a = 0, (2·id_6, 0, 0) lies in the Z_(2)-span of {(rho6(g), rho7(g), 1)}, so
2·L_Q^# ⊂ L_Q at 2 and D(L_Q)_2 is 2-elementary.  Exact (PARI), both S4 classes.  Output: denominators 14 / 7 / 7."""
import sys, numpy as np
sys.path.insert(0,'.'); sys.path.insert(0,'../psl2-7-operator'); sys.path.insert(0,'../psl2-7-build')
from stage3 import pari, lp, ALL
import glue2 as g2
for ci, cls in enumerate(g2.s4_classes()):
    perm = g2.point_action(cls)
    def rho7(g):           # P^1(F_7) permutation rep on 8 points, restricted to sum-zero lattice basis e_i - e_7
        P = np.zeros((8, 8), dtype=np.int64)
        for i in range(8): P[g[i], i] = 1
        B = np.zeros((8, 7), dtype=np.int64)
        for i in range(7): B[i, i] = 1; B[7, i] = -1
        X = P @ B                              # columns in Z^8, express in basis B: drop last coordinate
        return X[:7, :]
    rows = []
    for g in ALL:
        r6 = g2.rho6(perm(g)); r7 = rho7(g)
        rows.append(list(r6.flatten()) + list(r7.flatten()) + [1])
    A = pari.matrix(len(rows[0]), len(rows), [rows[j][i] for i in range(len(rows[0])) for j in range(len(rows))])  # columns = group elements
    # sanity: rho7 is a homomorphism-compatible rep? check one product
    def target(c):
        v = [0]*(36+49+1)
        for i in range(6): v[i*6+i] = c
        return pari.matrix(len(v), 1, v)
    H = pari.mathnf(A)                          # Z-basis of the Z-span (columns)
    print('class', ci, 'rank of span:', int(pari.matsize(H)[1]))
    for c in (1, 2, 4):
        x = pari.matsolve(H, target(c)) if int(pari.matsize(H)[0]) == int(pari.matsize(H)[1]) else None
        # general: solve H*x = t over Q via least squares on full column rank
        Ht = H.mattranspose(); x = pari.matsolve(Ht*H, Ht*target(c))
        ok = (H*x == target(c))
        den = int(pari.denominator(x))
        print(f'  ({c}·I6, 0, 0): in Q-span {bool(ok)}, denominator of coefficients {den} -> in Z_(2)-span: {bool(ok) and den % 2 == 1}')
