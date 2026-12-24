#!/usr/bin/env python3
"""MW128: the local coordinate at infinity and the depth filtration.
Model at infinity (s = 1/t): x' = s^22 x, y' = s^33 y, y'^2 + s^33 y' = x'^3 + s + a6 s^66; W(P) = x'/y' in k[[s]].
On points meeting O at infinity with order >= 5 (all class-c*t points; all phi(R) have order >= 11) the formal
group law is z1 + z2 + O(s^36) (degree-4 term a3 z1^2 z2^2 with a3 = s^33, degree-7 terms with a6 = s + ...), so
Omega(R) = W(phi R) mod s^36 is an F2-linear map L/2L -> k^25 (coefficients s^11..s^35).
Computes Omega on the basis of mw128_build.py and tests whether ker Omega lies in L_2/2L and in L_3/2L, and the
ranks of Omega(L_j).  Writes results/mw128_localW_%d.json" % PREC + "."""
import sys, os, json, time, random
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
import cypari2
pari = cypari2.Pari(); pari.allocatemem(4 * 10 ** 9)
pari('read("%s/gp/mw128.gp")' % R)
src = open(R + "/scripts/mw128_ct32_depth.py").read()
exec(src[src.index("NP, seed = 220, 0"):src.index("# validate the gcd pairing")])
PREC = int(sys.argv[1]) if len(sys.argv) > 1 else 36
pari("phiP(P) = [[P[1][1]^2, P[1][2]^2], fadd([P[2][1]^2, P[2][2]^2], [F, 1])]")
pari("ffint(c) = my(p = lift(c.pol)); if (type(p) != \"t_POL\", p = Pol(p, 'a)); sum(i = 0, 11, (polcoef(p, i, 'a) % 2) * 2^i)")
pari("""Wser(P) = { my(x = P[1], y = P[2], xs, ys);
  xs = subst(x[1], 't, 1/'s) / subst(x[2], 't, 1/'s) * 's^22;  ys = subst(y[1], 't, 1/'s) / subst(y[2], 't, 1/'s) * 's^33;
  (xs + O('s^(%d + 30))) / (ys + O('s^(%d + 30))) }""" % (PREC, PREC))
pari("Wbits(P, lo) = { my(w = Wser(P)); if (valuation(w, 's) < lo, error(\"order\")); concat(vector(%d - lo, j, my(cf = polcoef(w, lo + j - 1, 's)); vector(12, b, bittest(ffint(cf + 0*g), b - 1)))) }" % PREC)
t0 = time.time()
pari("OM = matrix(128, 12 * (%d - 11), i, j, 0); for (i = 1, 128, OM[i, ] = Wbits(phiP(PTS[ix[i]]), 11))" % PREC)
print("Omega on the 128 minimal points (%.0fs)" % (time.time() - t0), flush=True)
# basis b_j = sum_i BB[i, j] PTS[ix[i]]; BB has odd denominators -> reduce mod 2
pari("BB2 = matrix(128, 128, i, j, my(q = BB[i, j]); (numerator(q) * denominator(q)) % 2)")
pari("OMB = Mod(mattranspose(BB2) * OM, 2)")            # rows: Omega(b_j)
pari("PHI = PHI; Lj(k) = { my(A = G * PHI^(-k), d = denominator(A), MM, dd); if (d == 1, return(matid(128))); MM = matconcat([matid(128), mattranspose(A)]); dd = denominator(MM); mattranspose(mathnf(MM * dd) / dd)^-1 }")
res = {"rank_Omega": int(pari("matrank(OMB)"))}
pari("Kt = matker(mattranspose(OMB))")                   # coordinate vectors (columns) r in F2^128 with Omega(r) = 0
res["dim_ker"] = int(pari("#Kt"))
for j in (2, 3, 4):
    pari("Bj = Mod(Lj(%d), 2)" % (j - 1))                # columns: L_j generators (coordinates) mod 2 -> spans (L_j + 2L)/2L
    rj = int(pari("matrank(Bj)")); rjk = int(pari("matrank(matconcat([Bj, Kt]))"))
    res["L%d" % j] = {"dim (L_j+2L)/2L": rj, "ker Omega inside": rjk == rj, "rank Omega(L_j)": int(pari("matrank(mattranspose(Bj) * OMB)"))}
print(json.dumps(res, indent=1))
json.dump(res, open(R + "/results/mw128_localW_%d.json" % PREC + "", "w"), indent=1)
