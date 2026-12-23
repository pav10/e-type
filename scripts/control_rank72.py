#!/usr/bin/env python3
"""Positive control: Gamma72 = P_b (x) Leech over Z[alpha], alpha = (1+sqrt-7)/2 (Nebe; Coulangeon-Nebe Thm 5.3).
P_b = Barnes lattice, Hermitian Gram [[2, a, -1], [a', 2, a], [-1, a', 2]].  For the Leech structures we can build
(ideal lattices over Q(zeta_13, sqrt-7); not deduplicated), the minimum of the tensor
product must be 8 for the good structure(s) and 6 (or 4) for the others.
usage: control_rank72.py [block]"""
import sys, os, json, time
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from etype.search import *
K = (2, 1); N, t = K; block = int(sys.argv[1]) if len(sys.argv) > 1 else 60
a, ab = (0, 1), (1, -1)
Pb, JPb = herm_to_z([[(2, 0), a, (-1, 0)], [ab, (2, 0), a], [(-1, 0), ab, (2, 0)]], K)
print("Barnes: det %s, min %d, kissing %d (expected 7^3, 4, 42)" % (pari.factor(pari.matdet(Pb)), minimum_exact(Pb), count_short(Pb, 4)), flush=True)
L = leech_structures(K, ms=(13,))
cls = L                                                  # no deduplication: qfisom on these is slow
print("%d Leech structures" % len(L), flush=True)
rows = []
for k, P in enumerate(cls):
    G, J = tensor_OK(Pb, JPb, P["G"], P["J"], K)
    assert len(G) == 72 and pari.matdet(G) == 1 and is_even(G)
    t0 = time.time(); nr, x = bkz_shortest(G, block=block, target=6, input_coords=True)
    xv = pari.matrix(72, 1, x); assert (pari.mattranspose(xv) * G * xv)[0, 0] == nr
    aut = "-"
    print("class %d (m = %d, |Aut_h| = %s): shortest found %d  (%.0fs)" % (k, P["m"], aut, nr, time.time() - t0), flush=True)
    rows.append({"class": k, "m": P["m"], "aut": str(aut), "found": int(nr)})
json.dump(rows, open(os.path.join(RES, "control_rank72.json"), "w"))
