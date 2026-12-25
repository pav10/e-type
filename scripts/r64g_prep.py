#!/usr/bin/env python3
"""r64g: prepare a tensor lattice (scripts/r64g_tensor.py) with End_G(V) = F > Q for classification and twist scans.
F = Q[Z_1, ..., Z_r] (central matrices, column convention).  Computes: a primitive element, nf = nfinit, the O_F-closure
L' = O_F L (new basis), the matrices of the integral basis of O_F on L', for each prime p | 2*3*5*17 the generators pi of
the primes of F over p (bnfisprincipal; fails loudly if one is not principal), and the real embeddings of the integral basis.
Output: agentR/lat/P_<tag>.json and the GAP input agentR/lat/<tag>_loc_in.g for gap/r64g_local.g.
usage: r64g_prep.py tag"""
import sys, os, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
os.environ.setdefault("R92_SCRATCH", "/tmp/claude-0/s/163932664219/scratchpad/agentR")
import r92_common as C
pari = C.pari
LAT = "/tmp/claude-0/s/163932664219/scratchpad/agentR/lat/"
tag = sys.argv[1]
D = json.load(open(LAT + "T_%s.json" % tag)); n = D["rank"]
C.setmat("G0", D["gram"])
pari("gl = [" + ",".join(C.gp(g) for g in D["gens"]) + "]")
Zs = D["Z"]
for k, Z in enumerate(Zs): pari("Z%d = %s" % (k, C.gp(Z)))
assert pari("vecmin(vector(#gl, s, gl[s]~ * G0 * gl[s] == G0))")
for k in range(len(Zs)):
    assert pari("vecmin(vector(#gl, s, gl[s] * Z%d == Z%d * gl[s])) && Z%d~ * G0 == G0 * Z%d" % (k, k, k, k))
# primitive element
for c in range(0, 20):
    expr = " + ".join(["Z0"] + ["%d * Z%d" % (c + k, k) for k in range(1, len(Zs))]) if len(Zs) > 1 else "Z0"
    pari("Th = %s; f = minpoly(Th)" % expr)
    if int(pari("poldegree(f)")) == 2 ** len(Zs): break
e = int(pari("poldegree(f)")); print("field degree", e, " minpoly", pari("f"))
pari("f = polredbest(f, 1); T0 = f[2]; f = f[1]")         # T0: Mod(old root as poly in new root)
pari("nf = nfinit(f); bnf = bnfinit(f, 1); zk = nf.zk")
pari("Tnew = subst(lift(modreverse(Mod(T0, minpoly(Mod(T0, f)))) ), x, Th)") if False else None
# matrix of the new root: the new root r satisfies T0(r) = old root; r = lift(modreverse(T0))(old root)
pari("rinv = lift(modreverse(Mod(lift(T0), f))); Rt = subst(rinv, x, Th)")
pari("Rt = Rt + 0 * Th")
assert pari("subst(f, x, Rt) == 0")
pari("ev(a) = my(q = lift(nf_to_pol(a))); if(type(q) == \"t_POL\", subst(q, x, Rt), q * matid(%d))" % n)
pari("nf_to_pol(a) = nfbasistoalg(nf, a)")
pari("Om = vector(#zk, k, ev(nfalgtobasis(nf, zk[k])))")
pari("Lc = hnfq(matconcat(vector(#Om, k, Om[k])))")
assert int(pari("#Lc")) == n
print("index [O_F L : L] =", pari("1/matdet(Lc)"))
pari("Li = Lc^-1; G1 = Lc~ * G0 * Lc; c1 = content(G1); G1 = G1 / c1; U = qflllgram(G1, 1); G1 = U~ * G1 * U; Lc = Lc * U; Li = Lc^-1")
pari("gN = vector(#gl, s, Li * gl[s] * Lc); OmN = vector(#Om, k, Li * Om[k] * Lc)")
assert pari("vecmin(vector(#gN, s, denominator(gN[s]) == 1)) && vecmin(vector(#OmN, k, denominator(OmN[k]) == 1))")
print("bnf class group:", pari("bnf.cyc"), " fundamental units:", pari("bnf.fu"), " disc", pari("factor(nf.disc)"))
pis = []
for p in (2, 3, 5, 17):
    pari("dec = idealprimedec(nf, %d)" % p)
    lst = []
    for k in range(int(pari("#dec"))):
        pari("pr = dec[%d]; r = bnfisprincipal(bnf, pr)" % (k + 1))
        assert pari("r[1] == 0*r[1]"), "prime over %d not principal" % p
        pari("pig = r[2]; Pm = Li * ev(pig) * Lc")
        assert pari("denominator(Pm) == 1")
        lst.append({"e": int(pari("pr.e")), "f": int(pari("pr.f")), "pi": str(pari("nfbasistoalg(nf, pig)")), "M": C.getmat("Pm")})
    pis.append({"p": p, "primes": lst})
    print("p =", p, ":", [(q["e"], q["f"], q["pi"]) for q in lst])
emb = [[float(x) for x in row] for row in pari("vector(#zk, k, vector(%d, i, real(subst(zk[k], x, polroots(f)[i]))))" % e)]   # zk[k] at root i
emb_real = [[ (v.real if hasattr(v, "real") else v) for v in row] for row in emb]
out = {"tag": tag, "rank": n, "e": e, "f": str(pari("f")), "gram": C.getmat("G1"), "gens": [C.getmat("gN[%d]" % (s + 1)) for s in range(int(pari("#gN")))],
       "Om": [C.getmat("OmN[%d]" % (k + 1)) for k in range(e)], "zk": str(pari("zk")), "emb": emb_real, "units": str(pari("bnf.fu")),
       "pis": pis}
json.dump(out, open(LAT + "P_%s.json" % tag, "w"))
T = lambda M: [list(r) for r in zip(*M)]
js = lambda M: json.dumps(M).replace(" ", "")
pis_g = ",".join("[%d, [%s]]" % (q["p"], ",".join(js(T(r["M"])) for r in q["primes"] if r["f"] < e or r["e"] > 1 or True)) for q in pis)
open(LAT + "%s_loc_in.g" % tag, "w").write('DATA := rec(gens := [%s], primes := [2,3,5,17], out := "%s", maxlat := 4000, pis := [%s], cen := [%s]);\n' % (
    ",".join(js(T(g)) for g in out["gens"]), LAT + "%s_loc.json" % tag, pis_g, ",".join(js(T(M)) for M in out["Om"])))
print("det G1 =", pari("factor(matdet(G1))"))
