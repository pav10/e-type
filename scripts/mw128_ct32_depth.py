#!/usr/bin/env python3
"""MW128: depth of every class-c*t point of height 32 (one representative per orbit of translations and
F4-shifts, from mw128_ct32.py).  For a minimal point Q (polynomial, P.O = 0) and such a P (P.O = 5, only at infinity,
where Q does not meet O), <P, Q> = 16 - deg gcd(x_P - x_Q, y_P - y_Q).  Coordinates in the basis of
mw128_build.py come from the pairings with 128 independent minimal points.  Depth j(P) = 1 + max{k : G Phi^-k u in Z^128}.
Usage: mw128_ct32_depth.py classes.json (e.g. results/mw128_ct32.json, which also stores the results) [start] [count]   -> results/mw128_ct32_depth_<start>.json"""
import sys, os, json, time, random
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
import cypari2
pari = cypari2.Pari(); pari.allocatemem(4 * 10 ** 9)
pari('read("%s/gp/mw128.gp")' % R)
src = sys.argv[1]; start = int(sys.argv[2]) if len(sys.argv) > 2 else 0; count = int(sys.argv[3]) if len(sys.argv) > 3 else 10 ** 9
classes = json.load(open(src))["classes"][start:start + count]
NP, seed = 220, 0; rng = random.Random(seed)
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
t0 = time.time()
pari("GG = matrix(%d, %d, i, j, if (i == j, 22, if (i < j, pair(PTS[i], PTS[j]), 0))); for (i = 1, %d, for (j = 1, i - 1, GG[i, j] = GG[j, i]))" % (NP, NP, NP))
pari("ix = matindexrank(GG)[1]; GB = vecextract(GG, ix, ix); C = GB^-1 * vecextract(GG, ix, vector(%d, i, i))" % NP)
pari("Dn = denominator(C); H = mathnf(Dn * C) / Dn; H = H[, #H - 127 .. #H]; G = mattranspose(H) * GB * H; U = qflllgram(G, 1); G = mattranspose(U) * G * U; BB = H * U")
G0 = pari(json.load(open(R + "/results/mw128_gram.json"))["G"]); assert pari("G") == G0
pari("PHI = %s; Gi = G^-1; BBt = mattranspose(BB); QX = vector(#ix, i, PTS[ix[i]][1][1] / polcoef(PTS[ix[i]][1][2], 0, 't)); QY = vector(#ix, i, PTS[ix[i]][2][1] / polcoef(PTS[ix[i]][2][2], 0, 't))" % json.load(open(R + "/results/mw128_gens.json"))["phi"])
assert all(int(pari("poldegree(PTS[ix[%d]][1][2], 't) == 0 && poldegree(PTS[ix[%d]][2][2], 't) == 0" % (i, i))) for i in range(1, 129))
print("setup %.0fs" % (time.time() - t0), flush=True)
pari("ffi(n) = sum(i = 0, 11, bittest(n, i) * g^i) + 0*g")
pari("""mkpt(c, G) = my(x = c*'t + G^2, y = ASsolve(x^3 + F)); if (y === 0, error("no y")); [[x, 1 + 0*g], [y, 1 + 0*g]]""")
pari("""pv(P) = vector(#ix, i, 16 - poldegree(gcd(P[1][1] - QX[i], P[2][1] - QY[i]), 't))""")
pari("""dep(u) = my(k = 0); while (k < 6 && denominator(G * PHI^(-k-1) * u) == 1, k++); k + 1""")
# validate the gcd pairing against pair() on the first class
out = []; tl = time.time()
for n, cl in enumerate(classes):
    c = "ffi(%d)^-4" % cl["g16"]
    Gp = "ffi(%d)*'t^16 + ffi(%d)*'t^8 + ffi(%d)*'t^4 + ffi(%d)*'t^2 + ffi(%d)*'t + ffi(%d)" % (cl["g16"], cl["g8"], cl["g4"], cl["g2"], cl["g1"], cl["g0"])
    pari("P = mkpt(%s, %s)" % (c, Gp))
    if n == 0:
        assert int(pari("oncurve(P) && ht(P) == 32"))
        assert int(pari("my(p = pv(P)); sum(i = 1, 10, p[i] != pair(P, PTS[ix[i]])) == 0")), "gcd pairing mismatch"
    pari("u = Gi * BBt * mattranspose(pv(P))")
    assert int(pari("denominator(u)")) == 1
    d = int(pari("dep(u)"))
    out.append(d)
    if n % 200 == 0: print(n, "depth", d, "%.1fs" % (time.time() - tl), flush=True)
from collections import Counter
print("depth distribution:", dict(Counter(out)))
json.dump({"src": src, "start": start, "depths": out}, open(R + "/results/mw128_ct32_depth_%d.json" % start, "w"))
