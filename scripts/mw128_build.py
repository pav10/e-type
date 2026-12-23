#!/usr/bin/env python3
"""Build a Gram matrix of Elkies' MW128 (y^2 + y = x^3 + t^65 + a6 over F_4096(t)) from images of one
minimal point P0 under automorphisms (gp/mw128.gp).  The span of the points is computed exactly:
128 independent points, rational coordinates of the others, HNF.  Checks: rank 128, even, det 2^120,
norms of the LLL basis >= 22.  Saves results/mw128_gram.json.
usage: mw128_build.py [npoints] [seed]"""
import sys, os, json, time, random
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import cypari2
pari = cypari2.Pari(); pari.allocatemem(4 * 10 ** 9)
pari('read("%s")' % os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "gp", "mw128.gp"))
NP = int(sys.argv[1]) if len(sys.argv) > 1 else 260; rng = random.Random(int(sys.argv[2]) if len(sys.argv) > 2 else 0)
t0 = time.time()
pari("PTS = List([P0])")
F4 = ["1+0*g", "z^1365", "z^2730"]; S4 = ["0*g", "1+0*g", "z^1365", "z^2730"]
while int(pari("#PTS")) < NP:
    P = "PTS[%d]" % rng.randrange(1, int(pari("#PTS")) + 1)
    for _ in range(3):
        k = rng.randrange(3)
        if k == 0: P = "aut_scale(%s, %d)" % (P, rng.randrange(1, 65))
        elif k == 1: P = "aut_shift(%s, z^%d)" % (P, rng.randrange(4095))
        else: P = "aut_E0(%s, %s, %s)" % (P, rng.choice(F4), rng.choice(S4))
    pari("listput(PTS, %s)" % P)
pari("PTS = Vec(PTS)")
assert all(int(pari("ht(PTS[%d])" % i)) == 22 and int(pari("oncurve(PTS[%d])" % i)) == 1 for i in range(1, NP + 1))
print("%d minimal points (all on E, all of height 22)  (%.0fs)" % (NP, time.time() - t0), flush=True)
pari("GG = matrix(%d, %d, i, j, if (i == j, 22, if (i < j, pair(PTS[i], PTS[j]), 0)))" % (NP, NP))
pari("for (i = 1, %d, for (j = 1, i - 1, GG[i, j] = GG[j, i]))" % NP)
print("pairings done  (%.0fs)" % (time.time() - t0), flush=True)
# exact span: Gram of the points has rank r; lattice = Z-span
r = int(pari("matrank(GG)")); print("rank of the Gram matrix:", r, flush=True)
pari("ix = matindexrank(GG)[1]; GB = vecextract(GG, ix, ix); C = GB^-1 * vecextract(GG, ix, vector(%d, i, i))" % NP)   # coordinates
pari("Dn = denominator(C); H = mathnf(Dn * C) / Dn; H = H[, #H - %d + 1 .. #H]" % r)
pari("G = mattranspose(H) * GB * H; U = qflllgram(G, 1); G = mattranspose(U) * G * U")
det = pari("matdet(G)"); ev = all(int(pari("G[%d,%d]" % (i, i))) % 2 == 0 for i in range(1, r + 1))
mins = sorted(int(pari("G[%d,%d]" % (i, i))) for i in range(1, r + 1))
print("span: rank %d, det = %s = 2^%s, even %s, LLL diagonal min %d max %d  (%.0fs)" % (r, det, pari("valuation(%s, 2)" % det), ev, mins[0], mins[-1], time.time() - t0), flush=True)
json.dump({"rank": r, "det": str(det), "G": str(pari("G"))}, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results", "mw128_gram.json"), "w"))
