#!/usr/bin/env python3
"""PSL2(7): local invariant lattices in the rational irreducibles chi_6, chi_7, chi_8 and the block-weighted Hermite
constant Gamma_V (PLAN 8.47).

For V absolutely irreducible over Q with reference ZS-lattice X0 (form phi0) and a prime p at which the p-modular
constituents of V are pairwise non-isomorphic, the image of Z_p S in End(V) is a graduated order (Plesken); a Z_p S-lattice
in V is X_h = sum_i p^(h_i) E_i (E_i = block components of X0), h_i - h_j <= m_ij.  This script
  * enumerates all Z_p S-lattices in V up to scaling by repeatedly taking maximal sublattices (brute-force submodules of
    X/pX), assigns the type h by the simple quotients along the path and checks consistency;
  * checks that the set of types is exactly {h : h_i - h_j <= m_ij} (the graduated-order property, numerically);
  * computes the minimum mu_h of every lattice (all primes jointly) in the normalisation of phi0;
  * computes rho_J = min_h mu_h prod_p p^(2 e_{j_p}(h^(p))), e_j(h) = max_i (m_ij - h_i), for every tuple J = (j_p), and
    Gamma_V = exp( sum_J w_J log rho_J ) / det(phi0)^(1/n), w_J = prod_p n_{j_p}/n.
Output: results/r84_psl27_local.json.   Usage: python3 scripts/r84_psl27_local.py
"""
import itertools, json, math, os, sys
from fractions import Fraction
import cypari2
pari = cypari2.Pari(); pari.allocatemem(10**9, silent=True)
HERE = os.path.dirname(os.path.abspath(__file__))

# ---------- the group in three permutation models ----------
def perm_mats(perms, n):
    return [[[1 if perms_k[j] == i else 0 for j in range(n)] for i in range(n)] for perms_k in perms]  # columns: e_j -> e_perm(j)

def model_line():      # PSL2(7) on P^1(F_7) = {0..6, inf=7}: z+1 (order 7), -1/z
    t = [(z + 1) % 7 for z in range(7)] + [7]
    w = [7] + [(-pow(z, -1, 7)) % 7 for z in range(1, 7)] + [0]
    return [t, w], 8, 0          # index of the order-7 generator

def gl32():
    a = ((0, 1, 0), (0, 0, 1), (1, 1, 0)); b = ((1, 1, 0), (0, 1, 0), (0, 0, 1))   # Singer-type element and a transvection
    return a, b
def act(M, v): return tuple(sum(M[i][j] * v[j] for j in range(3)) % 2 for i in range(3))
def model_points():    # GL3(2) on the 7 nonzero vectors
    pts = [v for v in itertools.product((0, 1), repeat=3) if any(v)]
    a, b = gl32()
    return [[pts.index(act(g, v)) for v in pts] for g in (a, b)], 7, 0
def model_flags():     # GL3(2) on the 21 flags (point in line); line = nonzero functional f with f(v) = 0
    pts = [v for v in itertools.product((0, 1), repeat=3) if any(v)]
    fl = [(v, f) for v in pts for f in pts if sum(x * y for x, y in zip(v, f)) % 2 == 0]
    a, b = gl32()
    def inv_t(M):
        Mi = pari.matrix(3, 3, [x for r in M for x in r]); Mi = pari("(M) -> lift(Mod(M,2)^-1)~")(Mi)
        return tuple(tuple(int(Mi[i, j]) for j in range(3)) for i in range(3))
    out = []
    for g in (a, b):
        gi = inv_t(g)
        out.append([fl.index((act(g, v), act(gi, f))) for (v, f) in fl])
    return out, 21, 0, fl, pts

def pm(M): return pari.matrix(len(M), len(M[0]), [x for r in M for x in r])

def rep_chi7():
    perms, n, o7 = model_line(); mats = [pm(m) for m in perm_mats(perms, n)]
    B = pari.matrix(8, 7, [(1 if i == j else (-1 if i == 7 else 0)) for i in range(8) for j in range(7)])   # e_j - e_8
    return restrict(mats, B), o7
def rep_chi6():
    perms, n, o7 = model_points(); mats = [pm(m) for m in perm_mats(perms, n)]
    B = pari.matrix(7, 6, [(1 if i == j else (-1 if i == 6 else 0)) for i in range(7) for j in range(6)])
    return restrict(mats, B), o7
def rep_chi8():
    perms, n, o7, fl, pts = model_flags(); mats = [pm(m) for m in perm_mats(perms, n)]
    rows = [[1 if v == q else 0 for (v, f) in fl] for q in pts] + [[1 if f == q else 0 for (v, f) in fl] for q in pts]
    B = pari("(A) -> matkerint(A)")(pm(rows))
    assert pari.matsize(B)[1] == 8
    return restrict(mats, B), o7
def restrict(mats, B):
    Bt = B.mattranspose(); G0 = Bt * B
    gens = [pari("(B,g) -> matsolve(B~*B, B~*g*B)")(B, g) for g in mats]
    for g in gens: assert pari.denominator(g) == 1 and g.mattranspose() * G0 * g == G0
    return gens, G0

# ---------- maximal submodules of X/pX (GAP MeatAxe) ----------
import subprocess, tempfile
def maximal_submodules(gens_p, n, p):
    """Bases (lists of column vectors) of the maximal submodules of F_p^n under the column action of gens_p.
    GAP acts on row vectors, so the transposed matrices are passed."""
    gT = [[[M[j][i] for j in range(n)] for i in range(n)] for M in gens_p]
    code = 'm:=GModuleByMats(List(%s,x->x*One(GF(%d))),GF(%d));;for b in MTX.BasesMaximalSubmodules(m) do Print(List(b,r->List(r,IntFFE)),"\\n");od;QUIT;\n' % (
        str(gT).replace(" ", ""), p, p)
    with tempfile.NamedTemporaryFile("w", suffix=".g", delete=False) as f: f.write(code); fn = f.name
    out = subprocess.run(["gap", "-q", fn], capture_output=True, text=True).stdout.replace("\\\n", "").replace("\n ", "")
    os.unlink(fn)
    res = [[tuple(r) for r in eval(l)] for l in out.splitlines() if l.startswith("[")]
    assert res, out
    return res

def enumerate_lattices(gens, G0, p, o7):
    n = int(pari.matsize(G0)[0])
    idn = pari.matid(n)
    def key(B):
        H = pari.mathnf(B); c = 0
        while pari("(H,p) -> content(H) % p == 0")(H, p): H = H / p; c += 1
        return str(H), H, c
    k0, H0, c0 = key(idn)
    types = {k0: (H0, tuple())}      # primitive lattice -> (basis, path-multiset type as dict later)
    simple_ids = []                  # list of (dim, trace-signature)
    htype = {k0: {}}
    queue = [k0]
    while queue:
        k = queue.pop(); B, _ = types[k]; h = htype[k]
        Bi = B ** -1
        gp = []
        for g in gens:
            gx = Bi * g * B; assert pari.denominator(gx) == 1
            gp.append([[int(gx[i, j]) % p for j in range(n)] for i in range(n)])
        for basis in maximal_submodules(gp, n, p):
            dim = n - len(basis)
            tr_full = sum(gp[o7][i][i] for i in range(n)) % p
            Mb = pari.matrix(n, len(basis), [basis[j][i] for i in range(n) for j in range(len(basis))])
            imgs = pm(gp[o7]) * Mb
            sol = pari("(Mb,im,p) -> lift(matinverseimage(Mod(Mb,p), Mod(im,p)))")(Mb, imgs, p)
            trM = sum(int(sol[i, i]) for i in range(len(basis))) % p
            sig = (dim, (tr_full - trM) % p)
            if sig not in simple_ids: simple_ids.append(sig)
            # sublattice: B * (lifts of M basis) + p B
            lifts = pari.matrix(n, len(basis), [basis[j][i] for i in range(n) for j in range(len(basis))])
            newB = pari.matconcat([B * lifts, B * p])
            k2, H2, c2 = key(newB)
            h2 = dict(h); h2[sig] = h2.get(sig, 0) + 1
            if c2:                                    # became divisible by p: subtract the all-ones shift
                h2 = {s: h2.get(s, 0) - c2 for s in set(h2) | set(simple_ids)}
            if k2 not in types:
                types[k2] = (H2, None); htype[k2] = h2; queue.append(k2)
            else:
                types[k2] = types[k2]
                htype.setdefault("_pending", []).append((k2, h2))
    pending = htype.pop("_pending", [])
    sigs = sorted(simple_ids)
    def vec(h): return tuple(h.get(s, 0) for s in sigs)
    def norm(v): return tuple(x - min(v) for x in v)
    out = {k: norm(vec(h)) for k, h in htype.items()}
    for k2, h2 in pending: assert norm(vec(h2)) == out[k2], ("inconsistent type", vec(h2), out[k2])
    return sigs, {k: (types[k][0], out[k]) for k in types}

def analyse(name, gens, G0, primes, o7):
    n = int(pari.matsize(G0)[0]); det0 = int(pari.matdet(G0))
    loc = {}
    for p in primes:
        sigs, lats = enumerate_lattices(gens, G0, p, o7)
        hs = sorted(set(h for (_, h) in lats.values())); assert len(hs) == len(lats)
        r = len(sigs)
        m = [[max(h[i] - h[j] for h in hs) for j in range(r)] for i in range(r)]
        # graduated-order check: lattice types = integer points of {h_i - h_j <= m_ij}, min h = 0
        rng = range(0, max(max(row) for row in m) + 1)
        pts = [h for h in itertools.product(rng, repeat=r) if min(h) == 0 and all(h[i] - h[j] <= m[i][j] for i in range(r) for j in range(r))]
        assert sorted(pts) == hs, (name, p, len(pts), len(hs))
        loc[p] = dict(sigs=sigs, dims=[s[0] for s in sigs], m=m, lats={h: B for (B, h) in lats.values()})
        print("%s at %d: constituents %s, exponent matrix %s, %d lattices up to scaling (graduated-order check passed)" % (name, p, sigs, m, len(hs)), flush=True)
    # joint lattices and minima
    plist = list(loc)
    combos = list(itertools.product(*[sorted(loc[p]["lats"]) for p in plist]))
    mu = {}
    for hc in combos:
        # intersection of the p-power-index sublattices of X0: dual sum
        Bs = [loc[p]["lats"][h] for p, h in zip(plist, hc)]
        D = pari.matconcat([(B ** -1).mattranspose() for B in Bs])
        D = pari("(D) -> my(d=denominator(D)); mathnf(D*d)/d")(D)
        B = (D ** -1).mattranspose()
        assert pari.denominator(B) == 1
        G = B.mattranspose() * G0 * B
        mn = int(pari("(G) -> my(R=qflllgram(G)); qfminim(R~*G*R,,,2)[2]")(G)) if False else int(pari("(G) -> my(R=qflllgram(G), H=R~*G*R, b=vecmin(vector(#H,i,H[i,i]))); if(#qfminim(H,b-1,1)[3]==0, b, vecmin(apply(v->qfeval(H,v), Vec(qfminim(H,b-1)[3]))))")(G))
        mu[hc] = (mn, int(pari.matdet(G)))
    best = max(mu.items(), key=lambda kv: kv[1][0] / kv[1][1] ** (1.0 / n))
    # rho_J
    logG = 0.0; rho = {}
    for J in itertools.product(*[range(len(loc[p]["dims"])) for p in plist]):
        w = 1.0
        for p, j in zip(plist, J): w *= loc[p]["dims"][j] / n
        val = min(mn * math.prod(p ** (2 * max(loc[p]["m"][i][j] - h[i] for i in range(len(h)))) for p, h, j in zip(plist, hc, J))
                  for hc, (mn, _) in mu.items())
        rho[J] = val; logG += w * math.log(val)
    Gamma = math.exp(logG) / det0 ** (1.0 / n)
    print("%s: rank %d, det(phi0) = %d; best single lattice: gamma = %.4f (min %d, det %d); rho = %s; Gamma_V = %.4f" % (
        name, n, det0, best[1][0] / best[1][1] ** (1.0 / n), best[1][0], best[1][1], {str(k): v for k, v in rho.items()}, Gamma), flush=True)
    return dict(n=n, det0=det0, primes=plist, local={str(p): dict(sigs=loc[p]["sigs"], m=loc[p]["m"], types=sorted(loc[p]["lats"])) for p in plist},
                minima={str(k): v for k, v in mu.items()}, rho={str(k): v for k, v in rho.items()}, Gamma=Gamma,
                best_gamma=best[1][0] / best[1][1] ** (1.0 / n))

if __name__ == "__main__":
    res = {}
    (g7, G7), o = rep_chi7(); res["chi7"] = analyse("chi7", g7, G7, [2], o)
    (g6, G6), o = rep_chi6(); res["chi6"] = analyse("chi6", g6, G6, [2, 7], o)
    (g8, G8), o = rep_chi8(); res["chi8"] = analyse("chi8", g8, G8, [3, 7], o)
    json.dump(res, open(os.path.join(HERE, "..", "results", "r84_psl27_local.json"), "w"), indent=1)
