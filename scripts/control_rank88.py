#!/usr/bin/env python3
"""Positive control: the extremal even unimodular lattice of rank 88 of arXiv:2609.15633,
L = E (x)_{O_F} J over F = Q(sqrt-23):  E = O_F^4 with the Hermitian Gram of Remark 3.3 (an E8-structure),
J = a Hermitian unimodular O_F-lattice of rank 11 from an ideal of Q(zeta_23).
We rebuild E from the printed Gram, take ALL ideal lattices over Q(zeta_23) with alpha I conj(I) Diff = (sqrt-23)
from our own code, and run the kill tests.  Expected: for the paper's J (hmin 4) nothing below norm 8.
usage: control_rank88.py [block]"""
import sys, os, json, time
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from fractions import Fraction as F
from etype.search import *
K = (6, 1); block = int(sys.argv[1]) if len(sys.argv) > 1 else 60
q = lambda a, b: (F(a, 23), F(b, 23))
f4, fa, fa1 = q(4, -8), q(12, -1), q(11, 1)            # 4/s, alpha/s, (alpha-1)/s,  s = sqrt(-23) = 2 alpha - 1
neg = lambda p: (-p[0], -p[1])
one, zero = (1, 0), (0, 0)
H = [[one, zero, f4, fa], [zero, one, fa1, f4], [neg(f4), fa, one, zero], [fa1, neg(f4), zero, one]]
E, JE = herm_to_z(H, K)
assert pari.denominator(E) == 1 and pari.matdet(E) == 1 and is_even(E) and is_structure(E, JE, K)
print("E: even unimodular rank 8, min %d, %d vectors of norm 2 (E8: 240)" % (minimum_exact(E), 2 * count_short(E, 2) if False else count_short(E, 2)), flush=True)
t0 = time.time(); fam = ideal_family(K, 23, c="2*et-1")
print("%d ideal lattices over Q(zeta_23), Hermitian unimodular over O_F  (%.0fs)" % (len(fam), time.time() - t0), flush=True)
rows = []
for k, (G, J) in enumerate(fam):
    assert is_structure(G, J, K)
    mn = minimum_exact(G); kiss = count_short(G, mn)
    L, JL = tensor_OK(E, JE, G, J, K)
    assert len(L) == 88 and pari.matdet(L) == 1 and is_even(L)
    t0 = time.time(); nr, x = bkz_shortest(L, block=block, target=6, input_coords=True)
    xv = pari.matrix(88, 1, x); assert (pari.mattranspose(xv) * L * xv)[0, 0] == nr
    print("J#%d: det %s, min %d (hmin %d), kissing %d  ->  E (x) J: shortest found %d  (BKZ-%d, %.0fs)  [split vectors: %d]"
          % (k, pari.factor(pari.matdet(G)), mn, mn // 2, kiss, nr, block, time.time() - t0, mn), flush=True)
    rows.append({"J": k, "minJ": int(mn), "kissJ": int(kiss), "found": int(nr)})
    save("control88_J%d.json" % k, [{"G": G, "J": J}])
json.dump(rows, open(os.path.join(RES, "control_rank88.json"), "w"))
