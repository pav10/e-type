#!/usr/bin/env python3
"""Twist family through Gamma72.  Gamma72 = Barnes (x) Leech over Z[alpha], with the Leech lattice an ideal lattice over
E = Q(zeta_13, sqrt-7), is a Hermitian Z[zeta_13]-lattice of rank 6.  For a totally positive in R = Z[zeta_13 + 1/zeta_13]
the form Tr(a h) is again positive definite on the same module: Gram(a) = sum_k a_k G (Z^k + Z^-k), Z = multiplication by
zeta_13.  The dual of L_a is L_(1/a), so the family is closed under duality; a = 1 is Gamma72 (product 64).
Step 1: find the Leech structure(s) whose tensor has no vector of norm <= 6 (BKZ) and save G, Z.
Step 2: scan totally positive a of small norm (up to units: via LLL-reduction of the log-embedding is not needed, the scan
is over small coefficient vectors) and report upper bounds for min(L_a) min(L_a^*).   usage: gamma72_twist.py [amax] [block]"""
import sys, os, json, time, itertools, math
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from etype.search import *
from etype.core import _K, _kron
K = (2, 1); N, t = K
amax = int(sys.argv[1]) if len(sys.argv) > 1 else 2; block = int(sys.argv[2]) if len(sys.argv) > 2 else 30
out = os.path.join(RES, "gamma72_structure.json")
if not os.path.exists(out):
    a, ab = (0, 1), (1, -1)
    Pb, JPb = herm_to_z([[(2, 0), a, (-1, 0)], [ab, (2, 0), a], [(-1, 0), ab, (2, 0)]], K)
    pari("P = polcompositum(polcyclo(13), x^2 - %d*x + %d)[1]; P = polredbest(P); P = subst(P, x, t); bnf = bnfinit(P, 1)" % (t, N))
    pari("et = Mod(nfroots(bnf.nf, x^2 - %d*x + %d)[1], P); zz = Mod(nfroots(bnf.nf, polcyclo(13))[1], P)" % (t, N))
    R = pari("ideal_lattices(bnf, 1, [et, zz], 4)")
    found = None
    for i in range(len(R)):
        G, J, Z = R[i][2], R[i][3][0], R[i][3][1]
        if not (pari.matdet(G) == 1 and is_even(G) and count_short(G, 2) == 0): continue
        n1, n2 = 6, 24; I1, I2 = pari.matid(n1), pari.matid(n2); d = 4 * N - t * t
        Pr = -(_kron(JPb, I2) + _kron(I1, J) - t * pari.matid(n1 * n2)) * _kron(2 * JPb - t * I1, I2)
        B = pari.mathnf(Pr); assert len(B) == 72
        G72 = pari.mattranspose(B) * _kron(Pb, G) * B / d**2
        Z72 = pari.matinverseimage(B, _kron(I1, Z) * B)
        U = pari.qflllgram(G72, 1); G72 = pari.mattranspose(U) * G72 * U; Z72 = U**-1 * Z72 * U
        assert pari.matdet(G72) == 1 and is_even(G72) and pari.mattranspose(Z72) * G72 * Z72 == G72 and Z72**13 == 1
        # BKZ on one basis can miss norm-6 vectors; unit twists and dual bases are not reliable either (audit, PLAN 8.25).
        # Random unimodular changes of basis found norm 6 in 12/12 trials on the bad structures.
        import random as _r
        rg = _r.Random(i); nr = 99
        for k in range(12):
            Uk = pari.matid(72)
            for _ in range(288):
                a_, b_ = rg.sample(range(72), 2); E = pari.matid(72); E[a_, b_] = rg.choice((-1, 1)); Uk = Uk * E
            nr = min(nr, bkz_shortest(pari.mattranspose(Uk) * G72 * Uk, block=40)[0])
            if nr < 8: break
        print("Leech structure %d: tensor shortest found %d" % (i, nr), flush=True)
        if nr >= 8:
            found = {"leech_structure": i, "G": [[int(c) for c in r] for r in pari("Vec")(pari.mattranspose(G72))], "Z": [[int(c) for c in r] for r in pari("Vec")(pari.mattranspose(Z72))]}
            break
    assert found, "no Gamma72 structure found"
    json.dump(found, open(out, "w"))
D = json.load(open(out)); n = 72
G = pari.matrix(n, n, [c for r in D["G"] for c in r]); Z = pari.matrix(n, n, [c for r in D["Z"] for c in r])
Zi = Z**-1
Bk = [2 * G] + [G * (Z**k + Zi**k) for k in range(1, 6)]     # Tr(rho_k h), rho_0 = 2, rho_k = zeta^k + zeta^-k
for M in Bk: assert M == pari.mattranspose(M)
rho = [[2.0] + [2 * math.cos(2 * math.pi * k * j / 13) for k in range(1, 6)] for j in range(1, 7)]      # embeddings
def emb(c): return [sum(ci * r for ci, r in zip(c, row)) / 2 * (1 if True else 0) for row in rho]
seen = {}; rows = []
print("%-22s %10s %-22s %6s %6s %9s" % ("a (coeffs of 1, rho_1..rho_5)", "N(a)", "det", "min", "min*", "product"), flush=True)
cands = []
for c in itertools.product(range(-amax, amax + 1), repeat=6):
    if math.gcd(*c) != 1: continue
    e = [c[0] + sum(c[k] * rho[j][k] for k in range(1, 6)) for j in range(6)]
    if min(e) <= 1e-9: continue
    Na = round(math.prod(e))
    key = tuple(round(x / math.prod(e) ** (1 / 6), 6) for x in sorted(e))      # up to Galois conjugation: only the order-2 conjugates are known to give isometric lattices, so this drops some twists
    if key in seen: continue
    seen[key] = 1; cands.append((Na, c))
cands.sort()
print("%d candidates" % len(cands), flush=True)
for Na, c in cands:
    Ga = sum((ci * M for ci, M in zip(c[1:], Bk[1:])), c[0] * G)
    cc = pari.content(Ga); Ga = Ga / cc
    if any(int(Ga[i, i]) % 2 for i in range(n)): Ga = 2 * Ga
    Gi = Ga**-1; lev = pari.denominator(Gi); Gd = lev * Gi; cd = pari.content(Gd); Gd = Gd / cd
    if any(int(Gd[i, i]) % 2 for i in range(n)): Gd = 2 * Gd; cd = cd / 2
    m1 = int(bkz_shortest(Ga, block=block)[0]); m2 = int(bkz_shortest(Gd, block=block)[0])
    prod = m1 * m2 * float(cd) / float(lev)
    det = pari.factor(pari.matdet(Ga)); ds = " ".join("%s^%s" % (det[i, 0], det[i, 1]) for i in range(int(pari.matsize(det)[0]))) or "1"
    rows.append({"a": list(c), "N": Na, "det": ds, "min": m1, "min_dual_scaled": m2, "product": prod})
    print("%-22s %10d %-22s %6d %6d %9.3f %s" % (" ".join(map(str, c)), Na, ds, m1, m2, prod, "<-- WITNESS?" if prod >= 72 - 1e-9 else ""), flush=True)
    json.dump({"block": block, "rows": rows}, open(os.path.join(RES, "gamma72_twist.json"), "w"), indent=0)
best = max(rows, key=lambda r: r["product"]); print("best product %.3f at a = %s" % (best["product"], best["a"]))
