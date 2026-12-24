#!/usr/bin/env python3
"""Rebuild the tensor structure behind results/gamma72_structure.json (same steps as gamma72_twist.py) and keep the
intermediate data: Barnes (Pb, JPb), Leech (G, J, Z), the gluing basis B and the LLL transformation U, so that
Gamma72 = (B U)-lattice inside (Barnes (x) Leech)/7.  Checks that the Gram matrix agrees with the stored one.
Output: scratch cache g72_tensor.json (path in g72sub_common.SCR)."""
import sys, os, json
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from etype.search import *
from etype.core import _K, _kron
SCR = "/tmp/claude-0/s/163932664219/scratchpad/agentG"
K = (2, 1); N, t = K
D = json.load(open(os.path.join(RES, "gamma72_structure.json")))
a, ab = (0, 1), (1, -1)
Pb, JPb = herm_to_z([[(2, 0), a, (-1, 0)], [ab, (2, 0), a], [(-1, 0), ab, (2, 0)]], K)
pari("P = polcompositum(polcyclo(13), x^2 - %d*x + %d)[1]; P = polredbest(P); P = subst(P, x, t); bnf = bnfinit(P, 1)" % (t, N))
pari("et = Mod(nfroots(bnf.nf, x^2 - %d*x + %d)[1], P); zz = Mod(nfroots(bnf.nf, polcyclo(13))[1], P)" % (t, N))
R = pari("ideal_lattices(bnf, 1, [et, zz], 4)")
i = D["leech_structure"]
G, J, Z = R[i][2], R[i][3][0], R[i][3][1]
assert pari.matdet(G) == 1 and is_even(G) and count_short(G, 2) == 0
n1, n2 = 6, 24; I1, I2 = pari.matid(n1), pari.matid(n2); d = 4 * N - t * t
Pr = -(_kron(JPb, I2) + _kron(I1, J) - t * pari.matid(n1 * n2)) * _kron(2 * JPb - t * I1, I2)
B = pari.mathnf(Pr); assert len(B) == 72
G72 = pari.mattranspose(B) * _kron(Pb, G) * B / d**2
Z72 = pari.matinverseimage(B, _kron(I1, Z) * B)
U = pari.qflllgram(G72, 1); G72 = pari.mattranspose(U) * G72 * U; Z72 = U**-1 * Z72 * U
tol = lambda M: [[int(c) for c in r] for r in pari("Vec")(pari.mattranspose(M))]
ok = tol(G72) == D["G"] and tol(Z72) == D["Z"]
print("agrees with stored structure:", ok)
assert ok
json.dump({"Pb": tol(Pb), "JPb": tol(JPb), "G": tol(G), "J": tol(J), "Z": tol(Z), "BU": tol(B * U), "d": d,
           "pol": str(pari("P")), "et": str(pari("lift(et)")), "zz": str(pari("lift(zz)"))}, open(os.path.join(SCR, "g72_tensor.json"), "w"))
print("saved")
