#!/usr/bin/env python3
"""Twist family of a G-lattice written by gap/glattice.g (results/glat_<name>.json).
M has Gram G0 and a class sum Z generating the centre field F of End_G (totally real case: Z is self-adjoint).  For a
totally positive a in O_F the lattice L_a = (O_F M, Tr-form twisted by a) has Gram  B^T G0 a(Z) B.  The script scans
small a up to squares of units, reports BKZ upper bounds for min(L_a) min(L_a^*) and a bound for the whole real family
(product(t s) <= (max s / min s) product(t)).  With F = Q there is one lattice.
(glat_family1.py: copy of glat_family.py of 25 Dec with the line "worst = 0" restored.)
usage: glat_family1.py name [maxsamples] [block] [nproc]"""
import sys, json, os, math, itertools
from multiprocessing import Pool
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
name = sys.argv[1]; maxs = int(sys.argv[2]) if len(sys.argv) > 2 else 200
block = int(sys.argv[3]) if len(sys.argv) > 3 else 30; nproc = int(sys.argv[4]) if len(sys.argv) > 4 else 4
PRE = R + "/results/glat_%s" % name

def prepare():
    from etype.core import pari
    D = json.loads(open(PRE + ".json").read().replace("\\\n", "").replace("\n", "")); n = D["rank"]      # GAP wraps lines
    mat = lambda M: pari.matrix(n, n, [x for r in M for x in r])
    # GAP matrices act on row vectors: X = coordinates of images of basis vectors (rows).  Work with transposes (columns).
    G0 = mat(D["gram"]); gens = [pari.mattranspose(mat(g)) for g in D["gens"]]; Z = pari.mattranspose(mat(D["Z"]))
    for g in gens: assert pari.mattranspose(g) * G0 * g == G0
    if Z == 0:
        U = pari.qflllgram(G0, 1); G = pari.mattranspose(U) * G0 * U; G = G / pari.content(G)
        return {"n": n, "e": 1, "grams": [[[int(G[i, j]) for j in range(n)] for i in range(n)]], "emb": [[1.0]], "units": []}
    if pari.mattranspose(Z) * G0 != G0 * Z:                      # CM centre: keep its real subfield
        Zs = G0**-1 * pari.mattranspose(Z) * G0                   # adjoint = complex conjugate
        # Z + Zs can be 0 or generate too small a field (e.g. Z = i r); take the self-adjoint combination of largest degree
        Z = max([Z + Zs, Z * Zs, Z * Z + Zs * Zs, Z * Zs + Z + Zs], key=lambda T: int(pari.poldegree(pari.minpoly(T))))
        if pari.poldegree(pari.minpoly(Z)) == 1:
            Z = 0 * Z
    if pari.poldegree(pari.minpoly(Z)) == 1:
        U = pari.qflllgram(G0, 1); G = pari.mattranspose(U) * G0 * U; G = G / pari.content(G)
        return {"n": n, "e": 1, "grams": [[[int(G[i, j]) for j in range(n)] for i in range(n)]], "emb": [[1.0]], "units": []}
    f = pari.minpoly(Z); e = int(pari.poldegree(f))
    nf = pari.nfinit(f); zk = pari.nfbasis(f)                       # integral basis as polynomials in x (root of f)
    Om = [pari.subst(pari.Pol(zk[k]), "x", Z) if pari.poldegree(zk[k]) > 0 else pari.polcoef(zk[k] + 0 * pari("x"), 0) * pari.matid(n) for k in range(e)]
    A = pari.matconcat(Om); d = pari.denominator(A)
    B = pari.mathnf(d * A) / d; assert len(B) == n
    U = pari.qflllgram(pari.mattranspose(B) * G0 * B, 1); B = B * U
    grams = [pari.mattranspose(B) * G0 * Om[k] * B for k in range(e)]
    c = pari.content(pari.matconcat(grams)); grams = [g / c for g in grams]
    for g in grams: assert g == pari.mattranspose(g) and pari.denominator(g) == 1
    roots = [float(r) for r in pari.polroots(f).real()]
    emb = [[float(pari.subst(pari.Pol(zk[k]), "x", r)) for k in range(e)] for r in roots]      # emb[j][k] = sigma_j(omega_k)
    bnf = pari.bnfinit(f, 1); fu = bnf.bnf_get_fu()
    units = [[2 * math.log(abs(float(pari.subst(pari.lift(u), "x", r)))) for r in roots] for u in fu]
    return {"n": n, "e": e, "poly": str(f), "grams": [[[int(g[i, j]) for j in range(n)] for i in range(n)] for g in grams], "emb": emb, "units": units}

def work(c):
    from etype.core import pari, bkz_shortest
    P = json.load(open(PRE + "_prep.json")); n = P["n"]
    G = sum(ci * pari.matrix(n, n, [x for r in g for x in r]) for ci, g in zip(c, P["grams"]))
    G = G / pari.content(G)
    if any(int(G[i, i]) % 2 for i in range(n)): G = 2 * G
    Gi = G**-1; lev = pari.denominator(Gi); Gd = lev * Gi; cd = pari.content(Gd); Gd = Gd / cd
    if any(int(Gd[i, i]) % 2 for i in range(n)): Gd = 2 * Gd; cd = cd / 2
    m1 = int(bkz_shortest(G, block=block)[0]); m2 = int(bkz_shortest(Gd, block=block)[0])
    # canonical G-sublattices M_k = M cap p^k M^* (p | level): product for each, keep the best
    filt = []; fl = pari.factor(lev)
    for i in range(int(pari.matsize(fl)[0])):
        p, v = int(fl[i, 0]), int(fl[i, 1])
        for k in range(1, v + (0 if v > 1 else 0)):
            if len(filt) >= 6: break
            C = pari.matconcat([G / p**k, pari.matid(n)]); dd = pari.denominator(C); C = pari.mathnf(dd * C) / dd
            Bk = pari.mattranspose(C**-1); Gk = pari.mattranspose(Bk) * G * Bk; Gk = Gk / pari.content(Gk)
            Gki = Gk**-1; lk = pari.denominator(Gki); Gkd = lk * Gki; ck = pari.content(Gkd); Gkd = Gkd / ck
            a1 = int(bkz_shortest(Gk, block=block)[0]); a2 = int(bkz_shortest(Gkd, block=block)[0])
            filt.append([p, k, a1 * a2 * float(ck) / float(lk)])
    det = pari.factor(pari.matdet(G)); ds = " ".join("%s^%s" % (det[i, 0], det[i, 1]) for i in range(int(pari.matsize(det)[0]))) or "1"
    return {"a": list(c), "det": ds, "min": m1, "min_dual_scaled": m2, "product": max([m1 * m2 * float(cd) / float(lev)] + [f[2] for f in filt]), "base_product": m1 * m2 * float(cd) / float(lev), "filtration": filt}

if __name__ == "__main__":
    if not os.path.exists(PRE + "_prep.json"): json.dump(prepare(), open(PRE + "_prep.json", "w"))
    P = json.load(open(PRE + "_prep.json")); n, e = P["n"], P["e"]
    emb = np.array(P["emb"]); units = np.array(P["units"]).reshape(-1, e)
    shifts = np.array([sum(i * u for i, u in zip(idx, units)) if len(units) else np.zeros(e) for idx in itertools.product(range(-2, 3), repeat=len(units))])
    def spread(d):                                           # d: (..., e) log-differences; min over unit translates of max - min
        v = d[..., None, :] + shifts
        return (v.max(-1) - v.min(-1)).min(-1)
    logs = []; cands = []
    if e == 1: cands = [(1,)]; logs = [np.zeros(1)]
    else:
        for cmax in range(1, 12):
            for c in itertools.product(range(-cmax, cmax + 1), repeat=e):
                if max(abs(x) for x in c) != cmax or math.gcd(*c) != 1: continue
                ev = emb @ np.array(c, float)
                if ev.min() <= 1e-9: continue
                l = np.log(ev); l -= l.mean()
                if logs and spread(np.array(logs) - l).min() < 1e-6: continue
                logs.append(l); cands.append(c)
                if len(cands) >= maxs: break
            if len(cands) >= maxs: break
    print("%s: rank %d, centre field of degree %d%s; %d twists up to unit squares" % (name, n, e, " (%s)" % P.get("poly") if e > 1 else "", len(cands)), flush=True)
    with Pool(nproc) as pool: rows = pool.map(work, cands, chunksize=1)
    for r, l in zip(rows, logs): r["log"] = [float(x) for x in l]
    for r in sorted(rows, key=lambda r: -r["product"])[:12]:
        print("  a = %-16s det %-28s min %5d  min* %5d  product %7.3f %s" % (" ".join(map(str, r["a"])), r["det"], r["min"], r["min_dual_scaled"], r["product"], "<-- WITNESS?" if r["product"] >= n - 1e-9 else ""))
    best = max(r["product"] for r in rows); bound = best
    if e > 1:
        K = {2: 400, 3: 60, 4: 22}.get(e, 10); L = np.array([r["log"] for r in rows]); Pr = np.array([r["base_product"] for r in rows]); worst = 0     # the lemma covers the twists only, not their sublattices
        for idx in itertools.product(range(K), repeat=e - 1):
            pt = sum((i / K) * u for i, u in zip(idx, units))
            worst = max(worst, float((Pr * np.exp(spread(pt - L))).min()))
        cell = math.exp(float(spread(sum(u / K for u in units)[None, :])[0])) if True else 1
        cell = math.exp(sum(float(np.abs(u).max()) * 2 / K for u in units))
        bound = worst * cell
    else:
        bound = max(r["base_product"] for r in rows)
    print("  best product found %.3f (need %d); bound for the whole real family %.2f" % (best, n, bound))
    json.dump({"name": name, "rank": n, "field_degree": e, "block": block, "rows": rows, "best": best, "family_bound": bound}, open(PRE + "_family.json", "w"), indent=0)
