#!/usr/bin/env python3
"""Campaign C1, variant (d) (the rank-88 pattern at rank 64):  E (x)_{O_K} J  with
  E  = E8 with O_K-structure (ideal lattices over Q(zeta_m, sqrt-d), phi(m) = 4, c = 1),
  J  = O_K-rank 8 Hermitian lattice with O_K-valued form, Z-det (5d)^8 (phi(m) = 8, C * sqrt(-d), C conj(C) = 5).
Split vectors have norm Zmin(J), so Zmin(J) >= 18 is needed.  Screens every pair with Zmin(J) >= 18:
rank 64, det 5^32, even, then BKZ for norm <= 16 (vectors rechecked with Python integers).
usage: c1_survey_d.py d [d ...]"""
import sys, os, json, time
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from etype.search import *
def inv(G):
    mn = int(minimum_exact(G)); return (mn, int(count_short(G, mn)))
for d in map(int, sys.argv[1:]):
    K = ((d + 1) // 4, 1) if d % 4 == 3 else (d // 4, 0); N, t = K
    sq = "2*et-1" if t == 1 else "et"
    Es = {}
    for m in (5, 8, 12):
        for G, J in ideal_family(K, m, c="1"):
            if pari.matdet(G) == 1 and is_even(G) and len(G) == 8:
                Es.setdefault(m, (G, J))
    Js = {}
    for m in (15, 16, 20, 24):
        t0 = time.time()
        try:
            fam = modular_family(K, m, 5, extra=sq)
        except Exception as e:
            print("d=%d J m=%d failed: %s" % (d, m, str(e)[:60]), flush=True); continue
        good = [(G, J) for G, J in fam if len(G) == 16 and pari.matdet(G) == (5 * d) ** 8 and is_even(G)]
        ivs = sorted(inv(G) for G, J in good)
        print("d=%d J m=%d: %d ideal lattices, %d with det (5d)^8; (min, kissing): %s  (%.0fs)" % (d, m, len(fam), len(good), ivs, time.time() - t0), flush=True)
        for G, J in good:
            if inv(G)[0] >= 18: Js.setdefault((m,) + inv(G), (G, J))
    print("d=%d: E8-structures from m = %s; %d J with min >= 18" % (d, sorted(Es), len(Js)), flush=True)
    out = open(os.path.join(RES, "c1d_screen_d%d.jsonl" % d), "w")
    for mE, (E, JE) in Es.items():
        for key, (G, J) in Js.items():
            L, JL = tensor_OK(E, JE, G, J, K)
            if not (len(L) == 64 and pari.matdet(L) == 5 ** 32 and is_even(L)):
                print("  E(m=%d) (x) J%s: not in the genus" % (mE, key), flush=True); continue
            nr, x = bkz_shortest(L, block=60, target=2, input_coords=True)   # no early stop: report the best vector found
            Li = [[int(L[a, b]) for b in range(64)] for a in range(64)]; x = [int(e) for e in x]
            n = sum(x[a] * Li[a][b] * x[b] for a in range(64) for b in range(64)); assert n == nr
            print("  E(m=%d) (x) J%s: shortest found %d  %s" % (mE, key, n, "dead" if n <= 16 else "*** SURVIVOR ***"), flush=True)
            out.write(json.dumps({"d": d, "E": mE, "J": list(key), "norm": n, "x": x}) + "\n"); out.flush()
            if n > 16: save("c1d_SURVIVOR_d%d_%d_%s.json" % (d, mE, "_".join(map(str, key))), [{"G": L, "J": JL}])
