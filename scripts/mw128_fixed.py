#!/usr/bin/env python3
"""MW128: matrices of automorphisms on the lattice, and exact minima of the fixed sublattices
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
auts = {"s5": "aut_scale(P, 13)", "s13": "aut_scale(P, 5)", "s65": "aut_scale(P, 1)", "w": "aut_E0(P, z^1365, 0*g)", "tr": "aut_shift(P, z^7)"}
mats = {}
for name, ex in auts.items():
    t1 = time.time()
    pari("SP = vector(128, i, my(P = PTS[ix[i]]); %s)" % ex)
    pari("S = GB^-1 * matrix(128, 128, a, b, pair(PTS[ix[a]], SP[b])); A = BB^-1 * S * BB")
    ok = pari("denominator(A) == 1 && mattranspose(A) * G * A == G")
    o = int(pari("my(B = A, k = 1); while (B != matid(128), B = B * A; k++); k"))
    print("%s: integral automorphism of (L, G): %s, order %d  (%.0fs)" % (name, ok, o, time.time() - t1), flush=True)
    assert ok
    mats[name] = str(pari("A"))
json.dump(mats, open(R + "/results/mw128_auts.json", "w"))
pari("Gi = G^-1")
def fixed_dual(names):
    pari("Kc = matconcat(vector(%d, i, [0]))" % 0) if False else None
    M = "matconcat([%s]~)" % ", ".join("(%s - matid(128))" % ("A_" + n) for n in names)
    for n in names: pari("A_%s = %s" % (n, mats[n]))
    pari("Mx = %s * Gi; Mx = Mx * denominator(Mx); Ky = matkerint(Mx); GF = mattranspose(Ky) * Gi * Ky" % M)
    r = int(pari("#GF"))
    if r == 0: return 0, None, None
    pari("GF = qflllgram(GF, 1)~ * GF * qflllgram(GF, 1)")
    return r, pari("GF"), None
for names in (["s65"], ["s13"], ["s5"], ["w"], ["tr"], ["s5", "w"], ["s13", "w"], ["tr", "w"]):
    t1 = time.time(); r, GF, _ = fixed_dual(names)
    if r == 0: print("L*^<%s>: 0" % ",".join(names), flush=True); continue
    if r <= 48:
        mn = pari("qfminim(GF * denominator(GF), , 1, 2)")    # exact minimum (scaled)
        m = pari("qfminim(GF * denominator(GF), , 1, 2)[2] / denominator(GF)")
        print("L*^<%s>: rank %d, exact min %s  (%.0fs)" % (",".join(names), r, m, time.time() - t1), flush=True)
    else:
        print("L*^<%s>: rank %d, LLL diagonal min %s  (%.0fs)" % (",".join(names), r, min(GF[i, i] for i in range(r)), time.time() - t1), flush=True)
