#!/usr/bin/env python3
"""MW128: validate the local depth criterion (PLAN 8.17).  For class-c*t points P, P1 with the same c, and R0 with
P1 + pi R0 in L_4:  depth P >= 3  <=>  W(P) - W(P1) in Omega(L_2);  depth P >= 4  <=>  W(P) - W(P1) - Omega(R0) in Omega(L_3),
with W = x'/y' mod s^42 at infinity and Omega(R) = W(phi R) (F2-linear on L/2L).  Compared with exact depths for
height-32 points (depth 3) and height-40 points from c/ct40 (depth 2).  Usage: mw128_localW_check.py [n40]"""
import sys, os, json, time, random
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
sys.path.insert(0, os.path.join(R, "scripts"))
import cypari2
pari = cypari2.Pari(); pari.allocatemem(6 * 10 ** 9)
pari('read("%s/gp/mw128.gp")' % R)
src = open(R + "/scripts/mw128_ct32_depth.py").read()
exec(src[src.index("NP, seed = 220, 0"):src.index("# validate the gcd pairing")])
PREC = 42
pari("phiP(P) = [[P[1][1]^2, P[1][2]^2], fadd([P[2][1]^2, P[2][2]^2], [F, 1])]")
pari("ffint(c) = my(p = lift(c.pol)); if (type(p) != \"t_POL\", p = Pol(p, 'a)); sum(i = 0, 11, (polcoef(p, i, 'a) % 2) * 2^i)")
pari("""Wser(P) = { my(x = P[1], y = P[2], xs, ys);
  xs = subst(x[1], 't, 1/'s) / subst(x[2], 't, 1/'s) * 's^22;  ys = subst(y[1], 't, 1/'s) / subst(y[2], 't, 1/'s) * 's^33;
  (xs + O('s^(%d + 40))) / (ys + O('s^(%d + 40))) }""" % (PREC, PREC))
pari("Wv(P, lo) = { my(w = Wser(P)); concat(vector(%d - lo, j, my(cf = polcoef(w, lo + j - 1, 's)); vector(12, b, bittest(ffint(cf + 0*g), b - 1)))) }" % PREC)
pari("OM = matrix(128, 12 * (%d - 11), i, j, 0); for (i = 1, 128, OM[i, ] = Wv(phiP(PTS[ix[i]]), 11))" % PREC)
pari("BB2 = matrix(128, 128, i, j, my(q = BB[i, j]); (numerator(q) * denominator(q)) % 2); OMB = Mod(mattranspose(BB2) * OM, 2)")
pari("Lj(k) = { my(A = G * PHI^(-k), d = denominator(A), MM, dd); if (d == 1, return(matid(128))); MM = matconcat([matid(128), mattranspose(A)]); dd = denominator(MM); mattranspose(mathnf(MM * dd) / dd)^-1 }")
pari("B2 = Lj(1); B3 = Lj(2); B4 = Lj(3); OL2 = mattranspose(Mod(B2, 2)) * OMB; OL3 = mattranspose(Mod(B3, 2)) * OMB")
pari("inspan(M, v) = matrank(M) == matrank(matconcat([M; v]))")
pari("pvg(P) = { my(h = ht(P)); vector(#ix, i, 11 + (h - 22)/2 - poldegree(gcd(P[1][1] - QX[i] * P[1][2], P[2][1] - QY[i] * P[2][2]), 't)) }")
pari("coords(P) = Gi * BBt * mattranspose(pvg(P))")
# R0 for P1: solve u1 = PHI r + B4 z  (integral r, z)
pari("R0of(u1) = { my(M = matconcat([PHI, B4]), sol = matsolvemod(M, 0, u1)); if (sol === 0, error(\"no R0\")); sol[1..128] }")
from mw128_ct40_point import build
cl = json.load(open(R + "/results/mw128_ct32.json"))["classes"]
by16 = {}
for cc in cl: by16.setdefault(cc["g16"], []).append(cc)
def mk32(cc):
    pari("c = ffi(%d)^-4; Pt = mkpt(c, ffi(%d)*'t^16 + ffi(%d)*'t^8 + ffi(%d)*'t^4 + ffi(%d)*'t^2 + ffi(%d)*'t + ffi(%d))" % (cc["g16"], cc["g16"], cc["g8"], cc["g4"], cc["g2"], cc["g1"], cc["g0"]))
pari("topol(v) = sum(i = 1, #v, ffi(v[i]) * 't^(i - 1))")
def mk40(s):
    X, D2, Y, D3 = build(s)
    pari("Pt = [[topol(%s), topol(%s)], [topol(%s), topol(%s)]]" % (X, D2, Y, D3))
rng = random.Random(3); n40 = int(sys.argv[1]) if len(sys.argv) > 1 else 20
sols = []
for f in sorted(os.listdir(R + "/results/ct40c")):
    if f.startswith("part"):
        for line in open(R + "/results/ct40c/" + f):
            if line.startswith("SOL"):
                v = list(map(int, line.split()[1:])); keys = ["16", "10", "9", "8", "6", "5", "4", "2", "1", "0"]
                sols.append({"g16": v[0], "e": v[1:5], "p": dict(zip(keys, v[5:]))})
rng.shuffle(sols)
tests = []
for g16 in sorted(by16):
    c1 = rng.choice(by16[g16]); mk32(c1); pari("P1 = Pt; W1 = Wv(P1, 5); u1 = coords(P1); r0 = R0of(u1); OR0 = Mod(r0~, 2) * OMB; d1 = dep(u1)")
    cands = [("h32", cc) for cc in rng.sample(by16[g16], 4)] + [("h40", s) for s in [s for s in sols if s["g16"] == g16][:max(1, n40 // 6)]]
    for kind, obj in cands:
        (mk32 if kind == "h32" else mk40)(obj)
        pari("W = Wv(Pt, 5); dW = Mod(W - W1, 2)")
        same_low = int(pari("dW[1 .. 72] == Mod(vector(72), 2)"))       # coefficients s^5..s^10 agree
        pari("dv = dW[73 .. #dW]")
        in_all = int(pari("inspan(OMB, dv)")); pred3 = int(pari("inspan(OL2, dv)")); pred4 = int(pari("inspan(OL3, dv + OR0)"))
        d = int(pari("dep(coords(Pt))"))
        ok = (pred3 == (d >= 3)) and (pred4 == (d >= 4)) and same_low and in_all
        tests.append(ok); print(kind, "g16", g16, "exact depth", d, "pred>=3", pred3, "pred>=4", pred4, "low agree", same_low, "in Omega(L)", in_all, "OK" if ok else "MISMATCH", flush=True)
print("all consistent:", all(tests), len(tests))
# Identity check: W(P) - W(P') = Omega(Phi^-1 (u - u')) for pairs of class-c*t points with the same c.
ids = []
for g16 in sorted(by16):
    pool = [("h32", cc) for cc in rng.sample(by16[g16], 3)] + [("h40", s) for s in [s for s in sols if s["g16"] == g16][:3]]
    data = []
    for kind, obj in pool:
        (mk32 if kind == "h32" else mk40)(obj); pari("Wt = Wv(Pt, 11); ut = coords(Pt)")
        data.append((pari("Wt"), pari("ut")))
    for i in range(len(data)):
        for j in range(i + 1, len(data)):
            pari.set_real_precision if False else None
            ok = int(pari("my(r = PHI^-1 * (%s - %s)); denominator(r) == 1 && Mod(%s - %s, 2) == Mod(r~, 2) * OMB" % (data[i][1], data[j][1], data[i][0], data[j][0])))
            ids.append(ok)
print("identity W(P)-W(P') = Omega(pi^-1(P-P')) on", len(ids), "pairs:", all(ids))
# Reference values W*_c = W(P1) + Omega(R0) = W(P1 + pi R0) mod s^42 (P1 + pi R0 in L_4), at the exponents of the tests.
refs = {}
for g16 in sorted(by16):
    mk32(by16[g16][0]); pari("P1 = Pt; u1 = coords(P1); r0 = R0of(u1); Ws = Wv(P1, 5) + concat(vector(72), lift(Mod(r0~, 2) * OMB))")
    pari("Ws = Mod(Ws, 2)")
    refs[g16] = {m: int(pari("sum(b = 1, 12, lift(Ws[12 * (%d - 5) + b]) * 2^(b - 1))" % m)) for m in range(5, 42)}
    print("g16", g16, "W*:", " ".join("s^%d:%d" % (m, refs[g16][m]) for m in range(5, 42) if refs[g16][m]), flush=True)
json.dump({str(k): v for k, v in refs.items()}, open(R + "/results/mw128_localW_refs.json", "w"), indent=1)
