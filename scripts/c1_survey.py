#!/usr/bin/env python3
"""Campaign C1 (rank 64, 5-modular, min 18): survey of building blocks with O_K-structure, K = Q(sqrt-d).
For each d:  B8  = 5-modular candidates of rank 8  (ideal lattices over Q(zeta_m, sqrt-d), phi(m) = 4),
             B16 = 5-modular candidates of rank 16 (phi(m) = 8),
             J8  = Hermitian unimodular O_K-lattices of O_K-rank 8 (Z-rank 16, det d^8; phi(m) = 8).
Keeps even lattices of the right determinant, deduplicated by (min, kissing, next count); saves them to
results/c1_blocks_d<d>.json and prints min / kissing.
usage: c1_survey.py d [d ...]"""
import sys, os, json, time, collections
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from etype.search import *
def Kof(d): return ((d + 1) // 4, 1) if d % 4 == 3 else (d // 4, 0)
def inv(G):
    mn = int(minimum_exact(G)); return (mn, int(count_short(G, mn)), int(count_short(G, mn + 2)))
def keep(fam, det, K):
    out = {}
    for G, J in fam:
        if pari.matdet(G) != det or not is_even(G): continue
        assert is_structure(G, J, K)
        out.setdefault(inv(G), (G, J))
    return out
for d in map(int, sys.argv[1:]):
    K = Kof(d); N, t = K; assert disc(K) == d
    sq = "2*et-1" if t == 1 else "et"
    blocks = []
    for kind, ms, f, det in (("B8", (5, 8, 12), lambda m: modular_family(K, m, 5), 5 ** 4),
                             ("B16", (15, 16, 20, 24), lambda m: modular_family(K, m, 5), 5 ** 8),
                             ("J8", (15, 16, 20, 24), lambda m: ideal_family(K, m, c=sq), d ** 8)):
        for m in ms:
            t0 = time.time()
            try:
                fam = f(m)
            except Exception as e:
                print("d=%d %s m=%d: failed (%s)" % (d, kind, m, str(e)[:80]), flush=True); continue
            got = keep(fam, det, K)
            print("d=%d %s m=%d: %d ideal lattices, %d even with det ok; (min, kissing): %s  (%.0fs)"
                  % (d, kind, m, len(fam), len(got), sorted((k[0], k[1]) for k in got), time.time() - t0), flush=True)
            blocks += [{"kind": kind, "m": m, "inv": list(k), "G": G, "J": J} for k, (G, J) in got.items()]
    save("c1_blocks_d%d.json" % d, blocks)
