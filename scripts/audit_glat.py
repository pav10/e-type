#!/usr/bin/env python3
"""Audit of gap/glattice.g + scripts/glat_family.py on stored results (no BKZ).  For results/glat_<name>.json:
 1. generators (transposed) are integral, unimodular, preserve the Gram matrix; Z commutes with them; adjoint of Z.
 2. the stored prep (grams, emb, units): eigenvalues of gram_0^-1 gram_k = emb[j][k], each with multiplicity n/e;
    gram_0^-1 gram_k is integral (O_F-closure is O_F-stable); twisting by a unit square u^2 is an isometry
    (Gram(a u^2) = U^T Gram(a) U with U = matrix of u, unimodular).
 3. the O_F-closure recomputed here (lattice sum_k omega_k M) has the same determinant / elementary divisors as gram_0.
 4. family bound: recomputed with a finer grid / exact cell factor and random torus points; compare with glat_summary.
usage: audit_glat.py name [grid]"""
import sys, json, os, math, itertools, random
import numpy as np
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
import cypari2; pari = cypari2.Pari(); pari.allocatemem(2 * 10**9)
name = sys.argv[1]; T = pari.mattranspose
D = json.loads(open(R + "/results/glat_%s.json" % name).read().replace("\\\n", "").replace("\n", "")); n = D["rank"]
mat = lambda M: pari.matrix(n, n, [x for r in M for x in r])
G0 = mat(D["gram"]); gensrow = [mat(g) for g in D["gens"]]; Zrow = mat(D["Z"])
assert G0 == T(G0) and pari.qfsign(G0)[0] == n
for X in gensrow:                       # row convention: X G0 X^T = G0
    assert pari.denominator(X) == 1 and abs(pari.matdet(X)) == 1 and X * G0 * T(X) == G0
    assert X * Zrow == Zrow * X
print("1. %d generators integral, unimodular, isometries; Z central; Z integral: %s; Z self-adjoint: %s; minpoly(Z) = %s" % (len(gensrow), pari.denominator(Zrow) == 1, Zrow * G0 == G0 * T(Zrow), pari.minpoly(Zrow)))
# irreducibility over Q: commutant dimension = m^2 * e (random averaging is impossible without the group; use the kernel)
P = json.load(open(R + "/results/glat_%s_prep.json" % name)); e = P["e"]
gr = [mat(g) for g in P["grams"]]
if e == 1: print("   centre (real part) = Q: single lattice; nothing else to check"); sys.exit()
f = pari(P["poly"]); emb = np.array(P["emb"])
Zc = T(Zrow)
if T(Zc) * G0 != G0 * Zc: Zc = Zc + G0**-1 * T(Zc) * G0
assert pari.minpoly(Zc) == f and T(Zc) * G0 == G0 * Zc
g0i = gr[0]**-1
Ok = [g0i * g for g in gr]              # omega_k in the prep basis
for k in range(e):
    assert pari.denominator(Ok[k]) == 1
    mp = pari.minpoly(Ok[k]); cp = pari.charpoly(Ok[k]); assert cp == mp**(n // int(pari.poldegree(mp)))
    ev = sorted(float(x) for x in pari.polroots(pari.minpoly(Ok[k])).real()) if pari.poldegree(pari.minpoly(Ok[k])) > 0 else []
    col = sorted(set(round(x, 6) for x in emb[:, k]))
    assert len(ev) == len(col) and all(min(abs(x - y) for y in ev) < 1e-6 for x in col), (k, ev, col)
# joint: the embedding rows are consistent across k (omega_k = poly_k(theta)): check via zk
zk = pari.nfbasis(f); rts = [float(r) for r in pari.polroots(f).real()]
assert np.allclose(emb, [[float(pari.subst(pari.Pol(zk[k]), "x", r)) for k in range(e)] for r in rts])
th = None
for k in range(e):
    if pari.poldegree(pari.minpoly(Ok[k])) == e: th = k
for _ in range(5):                     # joint consistency: eigenvalues of sum c_k omega_k = emb @ c
    c = [random.randint(-5, 5) for _ in range(e)]; Oc = sum(ci * O for ci, O in zip(c, Ok)); mp = pari.minpoly(Oc)
    ev = sorted(float(x) for x in pari.polroots(mp).real()) if pari.poldegree(mp) > 0 else [float(c[0])]
    assert all(min(abs(x - y) for y in ev) < 1e-6 for x in emb @ np.array(c, float)) and len(set(np.round(emb @ np.array(c, float), 6))) == len(ev)
print("2a. gram_0^-1 gram_k integral, charpoly = minpoly^(n/e), eigenvalues match emb")
bnf = pari.bnfinit(f, 1); fu = bnf.bnf_get_fu(); nf = pari("(b)->b.nf")(bnf)
for i, u in enumerate(fu):
    ZK = pari.matconcat([pari.Colrev(pari.Pol(zk[k]), e) for k in range(e)]); uc_ = ZK**-1 * pari.Colrev(pari.lift(u), e); assert pari.denominator(uc_) == 1; uc = [int(x) for x in uc_]; U = sum(c * O for c, O in zip(uc, Ok))
    assert abs(pari.matdet(U)) == 1
    lg = [2 * math.log(abs(float(pari.subst(pari.lift(u), "x", r)))) for r in rts]; assert np.allclose(lg, P["units"][i]) and abs(sum(lg)) < 1e-9
    a = [random.randint(-3, 3) for _ in range(e)]; Ga = sum(c * g for c, g in zip(a, gr))
    assert T(U) * Ga * U == Ga * U * U and (Ga * U * U) == T(Ga * U * U)       # Gram(a u^2) = U^T Gram(a) U
print("2b. unit squares act by isometries U^T Gram(a) U = Gram(a u^2); stored unit logs = 2 log|sigma_j(u)|, sum 0;  %d fundamental units" % len(fu))
# 3. independent O_F-closure
Om = [pari.subst(pari.Pol(zk[k]), "x", "y") for k in range(e)]
OmM = []
for k in range(e):
    c = pari.Vecrev(pari.Pol(zk[k])); S = 0 * pari.matid(n); Pw = pari.matid(n)
    for j in range(len(c)): S = S + c[j] * Pw; Pw = Pw * Zc
    OmM.append(S)
A = pari.matconcat(OmM); d = pari.denominator(A); B = pari.mathnf(d * A) / d
Gc = T(B) * G0 * B; cc = pari.content(pari.matconcat([T(B) * G0 * O * B for O in OmM]))
assert pari.matsnf(Gc / cc) == pari.matsnf(gr[0]), "O_F-closure differs"
print("3. O_F-closure recomputed (Horner by hand): index [O_F M : M] = %s, same elementary divisors as stored gram_0" % (1 / pari.matdet(B)))
# 4. family bound
F = json.load(open(R + "/results/glat_%s_family.json" % name)); rows = F["rows"]
units = np.array(P["units"]).reshape(-1, e); r = len(units)
L = np.array([x["log"] for x in rows]); base = np.array([x["base_product"] for x in rows])
for x in rows:                                    # stored logs are those of the stored a
    ev = emb @ np.array(x["a"], float); assert ev.min() > 0; l = np.log(ev); assert np.allclose(l - l.mean(), x["log"])
    c = x["a"]; Ga = sum(ci * g for ci, g in zip(c, gr))
shifts = np.array([sum(i * u for i, u in zip(idx, units)) for idx in itertools.product(range(-3, 4), repeat=r)])
def spread(dv):
    v = dv[..., None, :] + shifts; return (v.max(-1) - v.min(-1)).min(-1)
def ub(pt): return float((base * np.exp(spread(pt - L))).min())
K = int(sys.argv[2]) if len(sys.argv) > 2 else {2: 400, 3: 60, 4: 22}[e]
worst = max(ub(sum((i / K) * u for i, u in zip(idx, units))) for idx in itertools.product(range(K), repeat=r))
# exact cell factor: sup over the cell of (max - min) is attained at a vertex (convexity)
cell = max(float(np.ptp(sum(b * u / K for b, u in zip(bits, units)))) for bits in itertools.product((0, 1), repeat=r))
cell_used = sum(float(np.abs(u).max()) * 2 / K for u in units)
rng = np.random.default_rng(0); rnd = max(ub(sum(t * u for t, u in zip(rng.random(r), units))) for _ in range(3000))
S = {x["name"]: x for x in json.load(open(R + "/results/glat_summary.json"))}.get(name)
print("4. grid K=%d: max over grid %.3f; cell factor exact exp(%.4f) = %.4f, used by the scripts exp(%.4f) = %.4f" % (K, worst, cell, math.exp(cell), cell_used, math.exp(cell_used)))
print("   bound (exact cell) %.2f; with the scripts' cell factor %.2f; glat_summary %s; max of the pointwise bound over 3000 random torus points %.2f; best base product %.2f"
      % (worst * math.exp(cell), worst * math.exp(cell_used), "%.2f" % S["family_bound"] if S else "-", rnd, base.max()))
