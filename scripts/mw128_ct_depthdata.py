#!/usr/bin/env python3
"""MW128: data for a depth criterion on class-c*t points.  P = P1 + phi^k(Q) with P1 a height-32 c*t point (depth 3),
Q minimal (and its images under automorphisms), k = 1, 2, 3.  For each P: n = number of poles of g (h = 32 + 2n), depth
(exact, via <P, Q_i> = 11 + P.O - deg gcd(...) and lattice coordinates), and invariants of D = denominator of g:
e1 = sum of poles, whether D is additive + constant (poles = coset of an F2-subspace), degrees of the irreducible factors.
Usage: mw128_ct_depthdata.py [count] -> results/mw128_ct_depthdata.json"""
import sys, os, json, time, random
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
import cypari2
pari = cypari2.Pari(); pari.allocatemem(4 * 10 ** 9)
pari('read("%s/gp/mw128.gp")' % R)
src = open(R + "/scripts/mw128_ct32_depth.py").read()
exec(src[src.index("NP, seed = 220, 0"):src.index("# validate the gcd pairing")])
count = int(sys.argv[1]) if len(sys.argv) > 1 else 40
pari("phiP(P) = [[P[1][1]^2, P[1][2]^2], fadd([P[2][1]^2, P[2][2]^2], [F, 1])]")
pari("""psq(p) = { my(d = poldegree(p, 't), r = 0); for (i = 0, d, my(a = polcoef(p, i, 't)); if (a != 0, if (i % 2, return(0)); r += fsqrt(a) * 't^(i/2))); r }""")
pari("""pvg(P) = { my(h = ht(P)); vector(#ix, i, 11 + (h - 22)/2 - poldegree(gcd(P[1][1] - QX[i] * P[1][2], P[2][1] - QY[i] * P[2][2]), 't)) }""")
pari("""inv(P, c) = { my(x = P[1], gg = fr(psq(x[1] + c*'t*x[2]), psq(x[2])), D = gg[2] / pollead(gg[2]), n = poldegree(D, 't), e1 = polcoef(D, n - 1, 't),
   add = 1, fa = factor(D)); for (i = 1, n - 1, if (polcoef(D, i, 't) != 0 && (i != 2^valuation(i, 2)), add = 0)); [n, e1 == 0, add, vecsort(apply(f -> poldegree(f, 't), fa[, 1]~))] }""")
cl = json.load(open(R + "/results/mw128_ct32.json"))["classes"]
rng = random.Random(5); out = []; t0 = time.time()
F4 = ["1+0*g", "z^1365", "z^2730"]; S4 = ["0*g", "1+0*g", "z^1365", "z^2730"]
for it in range(count):
    cc = cl[rng.randrange(len(cl))]
    pari("c = ffi(%d)^-4; P1 = mkpt(c, ffi(%d)*'t^16 + ffi(%d)*'t^8 + ffi(%d)*'t^4 + ffi(%d)*'t^2 + ffi(%d)*'t + ffi(%d))" % (cc["g16"], cc["g16"], cc["g8"], cc["g4"], cc["g2"], cc["g1"], cc["g0"]))
    Q = "PTS[%d]" % rng.randrange(1, 221)
    Q = "aut_shift(aut_scale(%s, %d), z^%d)" % (Q, rng.randrange(65), rng.randrange(4095))
    mode = os.environ.get("MODE", "phik")
    if mode == "phik":
        k = rng.choice([1, 1, 2, 2, 3])
        pari("R = %s; for (i = 1, %d, R = phiP(R)); P = add(P1, R)" % (Q, k))
    else:   # R = Q - tau_b Q (+ optionally another such difference), P = P1 + phi(R)
        k = "diff"
        pari("Rq = add(%s, neg(aut_shift(%s, z^%d)))" % (Q, Q, rng.randrange(4095)))
        if rng.random() < 0.5:
            Q2 = "aut_shift(aut_scale(PTS[%d], %d), z^%d)" % (rng.randrange(1, 221), rng.randrange(65), rng.randrange(4095))
            pari("Rq = add(Rq, add(%s, neg(aut_E0(%s, z^1365, 0*g))))" % (Q2, Q2)); k = "diff2"
        pari("u = Gi * BBt * mattranspose(pvg(Rq))"); dR = int(pari("dep(u)"))
        pari("P = add(P1, phiP(Rq))")
    if pari("P") == "O": continue
    h = int(pari("ht(P)"))
    iv = pari("inv(P, c)")
    pari("u = Gi * BBt * mattranspose(pvg(P))")
    if int(pari("denominator(u)")) != 1: print("non-integral coordinates?!"); continue
    d = int(pari("dep(u)"))
    rec = {"k": k, "depth_R": (dR if k in ("diff", "diff2") else None), "height": h, "n": int(iv[0]), "e1_zero": bool(int(iv[1])), "D_additive": bool(int(iv[2])), "factor_degrees": [int(x) for x in iv[3]], "depth": d}
    assert rec["height"] == 32 + 2 * rec["n"]
    out.append(rec); print(rec, "%.0fs" % (time.time() - t0), flush=True)
json.dump(out, open(R + "/results/mw128_ct_depthdata%s.json" % ("" if os.environ.get("MODE", "phik") == "phik" else "_" + os.environ["MODE"]), "w"), indent=0)
