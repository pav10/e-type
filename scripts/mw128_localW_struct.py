#!/usr/bin/env python3
"""MW128: where the depth information sits in Omega(R) = W(phi R) mod s^42 (PLAN 8.17).
For each exponent m in 11..41: rank over F2 of the s^m-coefficient (12 bits) of Omega(L), Omega(L_2), Omega(L_3);
and the ranks of the truncations to s^11..s^M.  Writes results/mw128_localW_struct.json."""
import sys, os, json, time, random
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
import cypari2
pari = cypari2.Pari(); pari.allocatemem(4 * 10 ** 9)
pari('read("%s/gp/mw128.gp")' % R)
src = open(R + "/scripts/mw128_ct32_depth.py").read()
exec(src[src.index("NP, seed = 220, 0"):src.index("# validate the gcd pairing")])
PREC = 42
pari("phiP(P) = [[P[1][1]^2, P[1][2]^2], fadd([P[2][1]^2, P[2][2]^2], [F, 1])]")
pari("ffint(c) = my(p = lift(c.pol)); if (type(p) != \"t_POL\", p = Pol(p, 'a)); sum(i = 0, 11, (polcoef(p, i, 'a) % 2) * 2^i)")
pari("""Wser(P) = { my(x = P[1], y = P[2], xs, ys);
  xs = subst(x[1], 't, 1/'s) / subst(x[2], 't, 1/'s) * 's^22;  ys = subst(y[1], 't, 1/'s) / subst(y[2], 't, 1/'s) * 's^33;
  (xs + O('s^(%d + 30))) / (ys + O('s^(%d + 30))) }""" % (PREC, PREC))
pari("Wbits(P, lo) = { my(w = Wser(P)); if (valuation(w, 's) < lo, error(\"order\")); concat(vector(%d - lo, j, my(cf = polcoef(w, lo + j - 1, 's)); vector(12, b, bittest(ffint(cf + 0*g), b - 1)))) }" % PREC)
pari("OM = matrix(128, 12 * (%d - 11), i, j, 0); for (i = 1, 128, OM[i, ] = Wbits(phiP(PTS[ix[i]]), 11))" % PREC)
pari("BB2 = matrix(128, 128, i, j, my(q = BB[i, j]); (numerator(q) * denominator(q)) % 2); OMB = Mod(mattranspose(BB2) * OM, 2)")
pari("Lj(k) = { my(A = G * PHI^(-k), d = denominator(A), MM, dd); if (d == 1, return(matid(128))); MM = matconcat([matid(128), mattranspose(A)]); dd = denominator(MM); mattranspose(mathnf(MM * dd) / dd)^-1 }")
pari("O1 = OMB; O2 = mattranspose(Mod(Lj(1), 2)) * OMB; O3 = mattranspose(Mod(Lj(2), 2)) * OMB")
res = {"per_exponent": {}, "truncation": {}}
for m in range(11, PREC):
    a, b = 12 * (m - 11) + 1, 12 * (m - 10)
    r = [int(pari("matrank(%s[, %d..%d])" % (O, a, b))) for O in ("O1", "O2", "O3")]
    t = [int(pari("matrank(%s[, 1..%d])" % (O, b))) for O in ("O1", "O2", "O3")]
    res["per_exponent"][m] = r; res["truncation"][m] = t
    print("s^%d  coeff ranks L,L2,L3 = %s   truncated to s^%d: %s" % (m, r, m, t), flush=True)
def cols(ms): return "concat([" + ", ".join("[%d..%d]" % (12 * (m - 11) + 1, 12 * (m - 10)) for m in ms) + "])"
for name, O, ms in [("L->L2 test", "O1", [11, 12, 15, 16, 27, 28, 31, 32]), ("L->L2 test, low only", "O1", [11, 12, 15, 16]),
                    ("L2->L3 test", "O2", [33, 35, 41]), ("L2->L3 on L3 (must be 0)", "O3", [33, 35, 41]), ("L->L2 on L2 (must be 0)", "O2", [11, 12, 15, 16, 27, 28, 31, 32])]:
    pari("cc = %s; Mp = matconcat(vector(#cc, i, %s[, cc[i]]))" % (cols(ms), O))
    r = int(pari("matrank(Mp)")); res["test " + name] = r; print(name, ms, "rank", r, flush=True)
json.dump(res, open(R + "/results/mw128_localW_struct.json", "w"), indent=1)
