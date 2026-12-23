#!/usr/bin/env python3
"""MW128: the phi-Selmer images of the deep classes.  The Selmer map L -> K/K^2, P -> x(P) mod K^2, is additive;
for a polynomial (minimal) point it is the odd part of x(t).  We read off the odd coefficients of the 220 minimal
points of mw128_build.py, express a basis of L_j = L cap pi^(j-1) L* as integer combinations of those points, and
report which coefficients (t^1, t^5, ..., t^21) the images of L_j use.  Writes results/mw128_selmer.json."""
import sys, os, json, time, random
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import cypari2
pari = cypari2.Pari(); pari.allocatemem(4 * 10 ** 9)
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
pari('read("%s/gp/mw128.gp")' % R)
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
print("rebuilt (%.0fs)" % (time.time() - t0), flush=True)
# odd coefficients of x for each point: check polynomial, degree 22, odd part only at t^{1 mod 4}
pari("""oddinfo(P) = my(x = P[1][1], d = P[1][2]); if (poldegree(d, 't) != 0, return(0)); x = x / polcoef(d, 0, 't);
   my(bad = sum(j = 0, 11, polcoef(x, 2*j + 1, 't) != 0 && (2*j + 1) % 4 == 3) + sum(j = 22, 40, polcoef(x, 2*j + 1, 't) != 0));
   [bad, vector(6, i, polcoef(x, 4*i - 3, 't))]""")
pari("""ffbits(c) = my(p = lift(c.pol)); if (type(p) != "t_POL", p = Pol(p, 'a)); vector(12, i, polcoef(p, i - 1, 'a) % 2)""")
pari("INF = vector(%d, i, oddinfo(PTS[i]))" % NP)
bad = [int(pari("INF[%d][1]" % (i + 1))) for i in range(NP)]
print("points with odd terms outside t^{1 mod 4}, deg <= 21:", sum(1 for b in bad if b), "of", NP, flush=True)
pari("SEL = matrix(72, %d, r, i, my(c = INF[i][2][(r - 1) \\ 12 + 1]); ffbits(c)[(r - 1) %% 12 + 1])" % NP)
# coordinates of the 220 points in the LLL basis BB: integer 128 x 220
pari("CO = BB^-1 * C"); assert pari("denominator(CO)") == 1
pari("M = matinverseimage(CO, matid(128))")       # rational right inverse: CO * M = I; need integral combination
# integral: use HNF with transform: CO * Ut = [0 | Hn], Hn = I up to unimodular since points generate L
pari("[Hn, Ut] = mathnf(CO, 1); Hn2 = CO * Ut; Kc = #Ut - 127")
assert pari("matdet(Hn) == 1 || matdet(Hn) == -1")
pari("Wb = Ut[, Kc .. #Ut] * Hn^-1")                # 220 x 128 integer matrix: CO * Wb = I
assert pari("denominator(Wb) == 1 && CO * Wb == matid(128)")
pari("PHI = %s" % json.load(open(R + "/results/mw128_gens.json"))["phi"])
pari("Gi = G^-1")
pari("Lj(k) = { my(A = G * PHI^(-k), d = denominator(A), MM, dd); if (d == 1, return(matid(128))); MM = matconcat([matid(128), mattranspose(A)]); dd = denominator(MM); mattranspose(mathnf(MM * dd) / dd)^-1 }")
names = ["t^1", "t^5", "t^9", "t^13", "t^17", "t^21"]
out = {}
for j in range(1, 6):
    pari("Bj = Lj(%d); Sj = (SEL * Wb * Bj) %% 2" % (j - 1))
    rk = int(pari("matrank(Mod(Sj, 2))"))
    used = [names[i] for i in range(6) if int(pari("matrank(Mod(Sj[%d .. %d, ], 2))" % (12 * i + 1, 12 * i + 12))) > 0]
    per = [int(pari("matrank(Mod(Sj[%d .. %d, ], 2))" % (12 * i + 1, 12 * i + 12))) for i in range(6)]
    print("depth >= %d: Selmer image of L_j has F2-rank %d; rank per coefficient %s %s" % (j, rk, dict(zip(names, per)), used), flush=True)
    out[j] = {"rank": rk, "per_coefficient": dict(zip(names, per))}
json.dump(out, open(R + "/results/mw128_selmer.json", "w"), indent=1)
