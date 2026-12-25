#!/usr/bin/env python3
"""r64g: the members of the twist family of module a (SL2(5) o SL2(17), 2 (x) 8, End F = Q(sqrt5, sqrt17), one G-lattice
class L up to F^*) with determinant 5^32 up to scaling.  det(L, Tr(a h)) = det(L, Tr h) * N(a)^16 with
det(L, Tr h) ~ 2^32 3^32 5^32 17^32, so (a) = p2^-1 p3^-1 q17^-1 * (square of an ideal) with p2 | 2, p3 | 3 (two choices each),
q17 | 17; a totally positive, modulo squares of units and F^*2 (a -> a c^2 gives an isometric lattice cL).
For each candidate: primitive integral Gram, determinant, parity, exponent of the discriminant group, and BKZ upper bounds
for min(L_a), min(L_a^#).  usage: r64g_det5.py [block]"""
import sys, os, json, itertools
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
os.environ.setdefault("R92_SCRATCH", "/tmp/claude-0/s/163932664219/scratchpad/agentR")
import r92_common as C
pari = C.pari
LAT = "/tmp/claude-0/s/163932664219/scratchpad/agentR/lat/"
block = int(sys.argv[1]) if len(sys.argv) > 1 else 30
P = json.load(open(LAT + "P_a.json")); n = P["rank"]; e = P["e"]
C.setmat("G1", P["gram"])
pari("f = %s; nf = nfinit(f); bnf = bnfinit(f, 1)" % P["f"])
for k, M in enumerate(P["Om"]): C.setmat("Om%d" % k, M)
pari("mat(a) = my(v = nfalgtobasis(nf, a)); sum(k = 1, %d, v[k] * [%s][k])" % (e, ",".join("Om%d" % k for k in range(e))))
pis = {q["p"]: [r["pi"] for r in q["primes"]] for q in P["pis"]}
# totally positive units modulo squares
pari("U = concat([-1], bnf.fu); sg(x) = vector(%d, i, real(subst(lift(x), x, polroots(f)[i])) > 0)" % e) if False else None
pari("fu = bnf.fu; rts = polroots(f); sgn(y) = vector(#rts, i, sign(real(subst(lift(Mod(y, f)), x, rts[i]))))")
units = [pari("fu[%d]" % (k + 1)) for k in range(e - 1)]
cands = []
for c2, c3 in itertools.product(pis[2], pis[3]):
    base = pari("1 / ((%s) * (%s) * (%s))" % (c2, c3, pis[17][0]))
    for eps in itertools.product([0, 1], repeat=e):          # sign -1 and the fundamental units
        pari("a = Mod(lift(%s), f) * (-1)^%d * %s" % (base, eps[0], " * ".join("fu[%d]^%d" % (k + 1, eps[k + 1]) for k in range(e - 1))))
        if all(int(s) > 0 for s in pari("sgn(lift(a))")):
            cands.append((c2, c3, eps))
print(len(cands), "totally positive candidates (units mod squares)")
out = []
for c2, c3, eps in cands:
    pari("a = Mod(lift(1 / ((%s) * (%s) * (%s))), f) * (-1)^%d * %s" % (c2, c3, pis[17][0], eps[0], " * ".join("fu[%d]^%d" % (k + 1, eps[k + 1]) for k in range(e - 1))))
    pari("Ma = mat(a); Ga = G1 * Ma; Ga = Ga / content(Ga); dg = matdet(Ga); Hi = Ga^-1; dh = denominator(Hi); Hi = Hi * dh")
    Ga = C.getmat("Ga"); Hi = C.getmat("Hi")
    even = bool(pari("vecmin(vector(#Ga, i, Ga[i,i] % 2 == 0))"))
    m1 = C.bkz_vectors(Ga, block=block)[0][0]; m2 = C.bkz_vectors(Hi, block=block)[0][0]
    rec = {"pi2": c2, "pi3": c3, "unit_exps": list(eps), "det": str(pari("factor(dg)")).replace(" ", ""), "even": even,
           "disc_exponent": int(pari("dh")), "min_ub": m1, "min_dual_ub": "%d/%d" % (m2, int(pari("dh"))), "product_ub": m1 * m2 / int(pari("dh"))}
    out.append(rec); print(rec, flush=True)
json.dump(out, open("/home/user/e-type/results/r64g_det5_a.json", "w"), indent=1)
