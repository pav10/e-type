#!/usr/bin/env python3
"""MW128: matrices of generators of the automorphism group (scalings, omega, E0-automorphisms, 12 translations)
and of the isogeny phi (phi^2 = -2) on the LLL basis of results/mw128_gram.json -> results/mw128_gens.json.
(Derived from mw128_fixed.py.)  Old description:
L*^H = L* cap V^H of the dual for cyclic subgroups H (upper bounds for min L*; dual vectors with
large stabilisers are the usual minimal ones).  Rebuilds the points of scripts/mw128_build.py (same seed).
Automorphisms: s5 (t -> zeta^13 t, order 5), s13 (t -> zeta^5 t, order 13), s65 (order 65),
w (x -> omega x, order 3), and a translation t -> t + b.
Saves results/mw128_auts.json (matrices in the LLL basis of results/mw128_gram.json)."""
import sys, os, json, time, random
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import cypari2
pari = cypari2.Pari(); pari.allocatemem(6 * 10 ** 9)
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
pari('read("%s/gp/mw128.gp")' % R)
NP, seed = 220, 0; rng = random.Random(seed)
pari("PTS = List([P0])")
F4 = ["1+0*g", "z^1365", "z^2730"]; S4 = ["0*g", "1+0*g", "z^1365", "z^2730"]
while int(pari("#PTS")) < NP:                       # identical to mw128_build.py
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
G0 = pari(json.load(open(R + "/results/mw128_gram.json"))["G"]); assert pari("G") == G0, "basis differs from mw128_gram.json"
print("points and basis rebuilt  (%.0fs)" % (time.time() - t0), flush=True)
# BB: lattice basis in terms of the rational basis PTS[ix].  An automorphism s: coordinates of s(PTS[ix[i]]) are
# GB^-1 * (pairings with PTS[ix]); matrix on the lattice basis = BB^-1 * S * BB.
# usage: mw128_gens.py [name ...]   (no names: all generators; names: compute only these and merge into the json)
auts = {"s65": "aut_scale(P, 1)", "w": "aut_E0(P, z^1365, 0*g)", "e1": "aut_E0(P, 1+0*g, 1+0*g)", "ew": "aut_E0(P, 1+0*g, z^1365)",
        "phi": "[fmul(P[1], P[1]), fadd(fmul(P[2], P[2]), [F, 1])]", "gal": "aut_gal(P)"}
for i in range(12): auts["tr%d" % i] = "aut_shift(P, z^%d)" % i
want = sys.argv[1:] or list(auts)
out = R + "/results/mw128_gens.json"
mats = json.load(open(out)) if sys.argv[1:] and os.path.exists(out) else {}
for name in want:
    ex = auts[name]; t1 = time.time()
    pari("SP = vector(128, i, my(P = PTS[ix[i]]); %s)" % ex)
    pari("S = GB^-1 * matrix(128, 128, a, b, pair(PTS[ix[a]], SP[b])); A = BB^-1 * S * BB")
    sc = 2 if name == "phi" else 1
    ok = pari("denominator(A) == 1 && mattranspose(A) * G * A == %d * G" % sc)
    print("%s: integral, scales the form by %d: %s  (%.0fs)" % (name, sc, ok, time.time() - t1), flush=True)
    assert ok
    mats[name] = str(pari("A"))
json.dump(mats, open(out, "w"))
