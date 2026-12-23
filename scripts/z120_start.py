#!/usr/bin/env python3
"""Rank-1 building blocks over E = Q(zeta_120): ideal lattices (I, alpha) with alpha I conj(I) Diff = C,
C conj(C) = (5)  (trace lattice of rank 32, det 5^16), with the matrix Z of multiplication by zeta_120.
Saves results/z120_rank1.json: [{"inv": [min, kissing], "G", "J" (= Z)}], deduplicated by (C index, min, kissing)."""
import sys, os, time
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from etype.search import *
t0 = time.time()
pari.allocatemem(4 * 10 ** 9)
pari("P = polcyclo(120, t); bnf = bnfinit(P, 1); ze = Mod(t, P);")
print("bnfinit: class group %s  (%.0fs)" % (pari("bnf.cyc"), time.time() - t0), flush=True)
nC = int(pari("CC = norm_ideals(bnf.nf, cm_conj(bnf.nf), 5); #CC"))
print("%d ideals C with C conj(C) = (5)" % nC, flush=True)
out = {}
for k in range(1, nC + 1):
    R = pari("ideal_lattices(bnf, CC[%d], [ze], 32)" % k)
    for i in range(len(R)):
        G, Z = lll(R[i][2], R[i][3][0])
        if len(G) != 32 or pari.matdet(G) != 5 ** 16 or not is_even(G): continue
        mn = int(minimum_exact(G)); key = (k, mn, int(count_short(G, mn)))
        out.setdefault(key, (G, Z))
    print("C #%d: %d lattices; (C, min, kissing) so far: %s  (%.0fs)" % (k, len(R), sorted(out), time.time() - t0), flush=True)
    save("z120_rank1.json", [{"inv": list(key), "G": G, "J": Z} for key, (G, Z) in out.items()])
