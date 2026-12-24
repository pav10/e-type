#!/usr/bin/env python3
"""Exact theta-series target list for even lattices of rank 72 and prime level p (Kitaoka E-type search).

Setting.  L even, rank n = 72, p L^* < L, det L = p^k, partner L' := L^*(p) = sqrt(p) L^* (even, det p^(n-k)),
m = min L, m' = min L' = p min L^*.  Wanted: min(L) min(L^*) >= n, i.e. m m' >= n p.

Theory used (all exact):
  * theta_L in M_w(Gamma_0(p), chi^k), w = n/2, chi = the quadratic character of conductor p (p odd);
    for p = 2 only even k occurs and the character is trivial.
  * W f (tau) := (tau/i)^(-w) f(-1/(p tau)).  W is multiplicative, and theta_{L'} = p^(k/2 - w) W theta_L.
    (This is "p^(k/2 - w/2) theta_L | W_p" for the usual normalised slash operator.)
  * generators g with exactly known W g = s p^(e/2) g~:
       lattice Lam (rank 2v, det p^j):   W theta_Lam = p^(v - j/2) theta_{Lam'}           e = 2v - j, s = +
       eta(tau)^a eta(p tau)^b:          W = p^(a/2) eta(tau)^b eta(p tau)^a               e = a,      s = +
       E4(tau) -> p^4 E4(p tau), E4(p tau) -> E4(tau), E6(tau) -> -p^6 E6(p tau), E6(p tau) -> -E6(tau)
    The character class of a monomial is e mod 2.  Monomials of weight w with e = k mod 2 are collected until
    their span has the full dimension of M_w(Gamma_0(p), chi^k) (Cohen-Oesterle, see dim_formula; cross-checked
    against PARI's mfdim).  Surplus monomials are used to verify that every linear relation among the f's is
    respected by the claimed W-images (this validates all factors and signs across generator types).
  * for each (k, m, m'): solve a_0 = 1, a_j = 0 (0 < 2j < m), b_0 = 1, b_j = 0 (0 < 2j < m') exactly, then an
    exact rational LP (own dictionary simplex, Bland's rule; every "infeasible" verdict is backed by an exactly
    verified Farkas certificate, every optimum by a dual certificate, every feasible verdict by an explicit point) for a_j >= 0, b_j >= 0 for all j < T (T beyond the
    Sturm bound w(p+1)/12), a_{m/2} >= 2, b_{m'/2} >= 2, and a congruence test (all a_j, b_j, j >= 1, even
    integers, solved with matsolvemod).

Usage:  python3 scripts/theta_targets72.py p          (p in 2,3,5,7,11,13; writes results/theta_targets72.{json,md})
        python3 scripts/theta_targets72.py validate   (known lattices)
        python3 scripts/theta_targets72.py report     (regenerate the .md from the .json)
"""
import sys, os, json, random, time
from fractions import Fraction as Fr
import cypari2

pari = cypari2.Pari()
pari.allocatemem(10 ** 9, silent=True)
HERE = os.path.dirname(os.path.abspath(__file__))
OUT_JSON = os.path.join(HERE, "..", "results", "theta_targets72.json")
OUT_MD = os.path.join(HERE, "..", "results", "theta_targets72.md")
MODP = (1 << 61) - 1

# ------------------------------------------------------------------------------------------------ series
def mul(a, b, T):
    c = [0] * T
    for i, x in enumerate(a):
        if x:
            for j in range(T - i):
                y = b[j]
                if y: c[i + j] += x * y
    return c

def sigma(n, e): return sum(d ** e for d in range(1, n + 1) if n % d == 0)
def E4(T): return [1] + [240 * sigma(n, 3) for n in range(1, T)]
def E6(T): return [1] + [-504 * sigma(n, 5) for n in range(1, T)]
def dilate(f, p, T):
    g = [0] * T
    for i, x in enumerate(f):
        if i * p < T: g[i * p] = x
    return g
def eta_quot(a, b, p, T):
    """q-expansion of eta(tau)^a eta(p tau)^b (needs 24 | a + p b)."""
    sh = (a + p * b) // 24; assert 24 * sh == a + p * b and sh >= 0
    v = pari("(a,b,p,T)->my(q='q+O('q^T)); Vec(eta(q)^a*eta(q^p)^b + O('q^T))")(a, b, p, T + 2)
    v = [int(x) for x in v]
    return ([0] * sh + v + [0] * T)[:T]
def theta_gram(G, T):
    G = pari(G); U = pari.qflllgram(G); G = U.mattranspose() * G * U
    v = pari.qfrep(G, 2 * T - 2, 1)
    return [1] + [2 * int(v[i]) for i in range(T - 1)]

# ------------------------------------------------------------------------------------------------ generators
SMALL = {  # small even lattices of level p (Gram matrices); partners p*G^-1 are added automatically
    2: {"D4": "[2,-1,0,0;-1,2,-1,-1;0,-1,2,0;0,-1,0,2]"},
    3: {"A2": "[2,1;1,2]", "E6": "[2,-1,0,0,0,0;-1,2,-1,0,0,0;0,-1,2,-1,0,-1;0,0,-1,2,-1,0;0,0,0,-1,2,0;0,0,-1,0,0,2]"},
    5: {"A4": "[2,-1,0,0;-1,2,-1,0;0,-1,2,-1;0,0,-1,2]", "Q5": "[2,-1,-1,-1;-1,4,-1,-1;-1,-1,4,-1;-1,-1,-1,4]"},
    7: {"B7": "[2,1;1,4]", "A6": "[2,-1,0,0,0,0;-1,2,-1,0,0,0;0,-1,2,-1,0,0;0,0,-1,2,-1,0;0,0,0,-1,2,-1;0,0,0,0,-1,2]"},
    11: {"B11": "[2,1;1,6]", "Q11": "[2,1,0,0;1,6,0,0;0,0,2,1;0,0,1,6]"},
    13: {"C13": "[2,-1,0,0;-1,2,-1,0;0,-1,2,-1;0,0,-1,4]"},
}

def valuation(x, p):
    v = 0
    while x % p == 0: x //= p; v += 1
    assert x == 1
    return v

def generators(p, T, eta_wmax=12):
    """list of dicts: name, w (weight), e, s, f (series), g (series) with W f = s p^(e/2) g."""
    gens = []
    def add(name, w, e, s, f, g): gens.append(dict(name=name, w=w, e=e, s=s, f=f, g=g))
    e4, e6 = E4(T), E6(T)
    add("E4", 4, 8, 1, e4, dilate(e4, p, T)); add("E4(p)", 4, 0, 1, dilate(e4, p, T), e4)
    add("E6", 6, 12, -1, e6, dilate(e6, p, T)); add("E6(p)", 6, 0, -1, dilate(e6, p, T), e6)
    for name, gs in SMALL[p].items():
        G = pari(gs); n = len(G); d = int(G.matdet()); j = valuation(d, p)
        Gp = p * G ** (-1)
        assert all(x.type() == "t_INT" for row in Gp for x in row) and all(int(Gp[i][i]) % 2 == 0 for i in range(n)), name
        f, g = theta_gram(G, T), theta_gram(Gp, T)
        add(name, n // 2, n - j, 1, f, g)
        if f != g: add(name + "'", n // 2, j, 1, g, f)           # partner: det p^(n-j), e = n - (n-j) = j
    for w in range(1, eta_wmax + 1):
        for a in range(-2 * w * p, 2 * w * p + 1):
            b = 2 * w - a
            if (a + p * b) % 24 or (p * a + b) % 24 or a + p * b < 0 or p * a + b < 0: continue
            add("eta^%d.eta(p)^%d" % (a, b), w, a, 1, eta_quot(a, b, p, T), eta_quot(b, a, p, T))
    return gens

def legendre(x, p):
    x %= p
    if x == 0: return 0
    return 1 if pow(x, (p - 1) // 2, p) == 1 else -1

def dim_formula(p, w, par):
    """Cohen-Oesterle for level p prime, weight w >= 3 (or w = 2 with non-trivial character), character chi^par with
    chi the Legendre symbol mod p (requires chi^par(-1) = (-1)^w):
       dim M_w = (w-1)(p+1)/12 + 1 + g4(w) sum_{x^2+1=0 (p)} chi(x) + g3(w) sum_{x^2+x+1=0 (p)} chi(x),
    g4 = 1/4, 0, -1/4, 0 for w = 0,1,2,3 mod 4;  g3 = 1/3, 0, -1/3 for w = 0,1,2 mod 3 (roots counted without multiplicity)."""
    chi = (lambda x: legendre(x, p) ** par) if (par % 2 and p > 2) else (lambda x: 1 if x % p else 0)
    g4 = [Fr(1, 4), 0, Fr(-1, 4), 0][w % 4]; g3 = [Fr(1, 3), 0, Fr(-1, 3)][w % 3]
    s4 = sum(chi(x) for x in range(p) if (x * x + 1) % p == 0); s3 = sum(chi(x) for x in range(p) if (x * x + x + 1) % p == 0)
    d = Fr((w - 1) * (p + 1), 12) + 1 + g4 * s4 + g3 * s3
    assert d.denominator == 1
    return int(d)

def pari_dim(p, w, par):
    if par % 2 == 0 or p == 2: return int(pari("mfdim([%d,%d,1],4)" % (p, w)))
    return int(pari("mfdim([%d,%d,Mod(znprimroot(%d),%d)^%d],4)" % (p, w, p, p, (p - 1) // 2)))

class Space:
    """basis f_i of M_w(Gamma_0(p), chi^par) (integer series, T terms) with W f_i = s_i p^(e_i/2) g_i."""
    def __init__(self, p, n, par, T=None, extra=40, seed=1, verbose=True):
        w = n // 2; assert n % 2 == 0
        self.p, self.n, self.w, self.par = p, n, w, par
        self.sturm = w * (p + 1) // 12
        self.T = T = T or max(100, 2 * self.sturm + 16)
        self.dim = dim_formula(p, w, par)
        assert self.dim == pari_dim(p, w, par), "dimension formula disagrees with PARI mfdim"
        gens = generators(p, T); rng = random.Random(seed)
        cache = {}
        def power(i, x):                                    # (f^x, g^x) of generator i
            if (i, x) not in cache:
                if x == 0: cache[(i, x)] = ([1] + [0] * (T - 1),) * 2
                else:
                    F, G = power(i, x - 1); cache[(i, x)] = (mul(F, gens[i]["f"], T), mul(G, gens[i]["g"], T))
            return cache[(i, x)]
        def monomial(ex):
            F = G = [1] + [0] * (T - 1); e = 0; s = 1
            for i, x in sorted(ex.items()):
                Fi, Gi = power(i, x); F = mul(F, Fi, T); G = mul(G, Gi, T); e += x * gens[i]["e"]; s *= gens[i]["s"] ** x
            return F, G, e, s
        def draw():
            while True:
                ex = {}; rem = w
                while rem > 0:
                    ok = [i for i, g in enumerate(gens) if g["w"] <= rem]
                    if not ok: break
                    i = rng.choice(ok); x = rng.randint(1, max(1, rem // gens[i]["w"])) if rng.random() < 0.5 else 1
                    ex[i] = ex.get(i, 0) + x; rem -= x * gens[i]["w"]
                if rem == 0 and sum(x * gens[i]["e"] for i, x in ex.items()) % 2 == par % 2: return ex
        ech = []; seen = set(); self.basis = []; surplus = []; tries = 0
        def reduce(v):
            v = [x % MODP for x in v]
            for piv, row in ech:
                if v[piv]:
                    c = v[piv]; v = [(x - c * y) % MODP for x, y in zip(v, row)]
            return v
        while (len(self.basis) < self.dim or len(surplus) < extra) and tries < 20000:
            tries += 1; ex = draw(); key = tuple(sorted(ex.items()))
            if key in seen: continue
            seen.add(key)
            if len(self.basis) == self.dim: surplus.append(monomial(ex) + (key,)); continue
            F, G, e, s = monomial(ex); v = reduce(F)
            piv = next((i for i, x in enumerate(v) if x), None)
            if piv is None:
                if len(surplus) < extra: surplus.append((F, G, e, s, key))
                continue
            inv = pow(v[piv], MODP - 2, MODP); ech.append((piv, [x * inv % MODP for x in v])); self.basis.append((F, G, e, s, key))
        self.names = [" ".join("%s^%d" % (gens[i]["name"], x) for i, x in key) for *_, key in self.basis]
        self.full = len(self.basis) == self.dim
        d = len(self.basis)
        self.Fm = pari.matrix(T, d, [self.basis[i][0][j] for j in range(T) for i in range(d)])       # columns = basis
        self.Gm = pari.matrix(T, d, [self.basis[i][1][j] for j in range(T) for i in range(d)])
        assert int(pari.matrank(self.Fm)) == d
        # every relation among the f's must be respected by W
        nchk = 0
        for F, G, e, s, key in surplus:
            c = pari.matinverseimage(self.Fm, pari.matrix(T, 1, F)[0])
            if len(c) == 0:
                assert not self.full, "monomial outside a space of full dimension?!"; continue
            lhs = [Fr(0)] * T
            for i in range(d):
                ci = Fr(int(c[i].numerator()), int(c[i].denominator()))
                if ci:
                    de = self.basis[i][2] - e; assert de % 2 == 0
                    fac = ci * self.basis[i][3] * s * Fr(p) ** (de // 2)
                    for j, x in enumerate(self.basis[i][1]):
                        if x: lhs[j] += fac * x
            assert lhs == [Fr(x) for x in G], "W-inconsistency for monomial %s" % (key,)
            nchk += 1
        self.nchk = nchk
        if verbose:
            print("p=%d n=%d chi^%d: dim %d (formula = mfdim), spanned %d by %d generators (%d monomials tried), T=%d (Sturm %d), "
                  "%d surplus relations W-consistent" % (p, n, par % 2, self.dim, d, len(gens), tries, T, self.sturm, nchk), flush=True)

    def rows(self, k):
        """pari matrix (2T x d): rows 0..T-1 give a_j(c), rows T..2T-1 give b_j(c) for theta_L = sum c_i f_i, det L = p^k."""
        p, w, T, d = self.p, self.w, self.T, len(self.basis)
        assert (k - self.par) % 2 == 0
        sc = []
        for (F, G, e, s, key) in self.basis:
            assert (e + k) % 2 == 0
            sc.append(pari(s) * pari(p) ** ((e + k) // 2 - w))
        return pari('(A,B)->matconcat([A;B])')(self.Fm, self.Gm * pari.matdiagonal(sc))

# ------------------------------------------------------------------------------------------------ exact LP
def lp_multi(D, d, objs):
    """variables z >= 0 (r of them); constraints D z + d >= 0 (rows); objs = list of (coeffs, const) to MAXIMISE.
    Returns ('infeasible', None) or ('feasible', [(status, value)], point).  Exact dictionary simplex, Bland's rule."""
    r = len(D[0]) if D else len(objs[0][0]); m = len(D)
    # dictionary: basic x_B[i] = t[i][0] + sum_j t[i][1+j] x_N[j];   variable ids: z_j = j, slack_i = r + i, x0 = r + m
    t = [[Fr(d[i])] + [Fr(x) for x in D[i]] for i in range(m)]
    N = list(range(r)); B = [r + i for i in range(m)]
    def pivot(t, extra, i, j):
        """x_N[j] enters, x_B[i] leaves"""
        row = t[i]; a = row[1 + j]
        new = [-x / a for x in row]; new[1 + j] = 1 / a
        for R in t + extra:
            if R is row: continue
            c = R[1 + j]
            if c:
                R[1 + j] = 0
                for q, x in enumerate(new):
                    if x: R[q] += c * x
        t[i] = new; B[i], N[j] = N[j], B[i]
    def run(t, obj, extra):
        """maximise obj row (list, same layout); returns 'optimal' | 'unbounded'"""
        while True:
            cand = [j for j in range(len(N)) if obj[1 + j] > 0]
            if not cand: return "optimal"
            j = min(cand, key=lambda q: N[q]); best = None
            for i in range(len(t)):
                c = t[i][1 + j]
                if c < 0:
                    ratio = t[i][0] / -c
                    if best is None or ratio < best[0] or (ratio == best[0] and B[i] < B[best[1]]): best = (ratio, i)
            if best is None: return "unbounded"
            pivot(t, extra + [obj], best[1], j)
    orows = [[Fr(c0)] + [Fr(x) for x in co] for co, c0 in objs]
    if m and min(row[0] for row in t) < 0:                 # phase 1
        for row in t: row.append(Fr(1))
        for row in orows: row.append(Fr(0))
        N.append(r + m)
        ph = [Fr(0)] * (r + 1) + [Fr(-1)]
        i0 = min(range(m), key=lambda i: (t[i][0], B[i]))
        pivot(t, orows + [ph], i0, r)
        run(t, ph, orows)
        if ph[0] < 0:
            # Farkas certificate, checked independently of the pivoting: y >= 0 with y.D <= 0 and y.d < 0
            y = {N[j] - r: -ph[1 + j] for j in range(len(N)) if r <= N[j] < r + m and ph[1 + j]}
            assert all(v > 0 for v in y.values())
            assert all(sum(v * D[i][c] for i, v in y.items()) <= 0 for c in range(r)) and sum(v * d[i] for i, v in y.items()) < 0, "bad Farkas certificate"
            return "infeasible", None, None
        if r + m in B:                                     # x0 basic at value 0: pivot it out
            i = B.index(r + m); j = next(q for q in range(len(N)) if t[i][1 + q] != 0); pivot(t, orows, i, j)
        j = N.index(r + m)
        for row in t + orows: del row[1 + j]
        del N[j]
    res = []
    def point(tt, NN, BB):
        z = [Fr(0)] * r
        for i, b in enumerate(BB):
            if b < r: z[b] = tt[i][0]
        return z
    pt = point(t, N, B)
    assert all(x >= 0 for x in pt) and all(sum(a * x for a, x in zip(D[i], pt) if a) + d[i] >= 0 for i in range(m)), "bad feasible point"
    for q in range(len(orows)):
        t2 = [row[:] for row in t]; N0, B0 = N[:], B[:]; obj = orows[q][:]
        st = run(t2, obj, [])
        if st == "optimal":                                # dual certificate: c + y.D <= 0, c0 + y.d = value, y >= 0
            co, c0 = objs[q]
            y = {N[j] - r: -obj[1 + j] for j in range(len(N)) if r <= N[j] < r + m and obj[1 + j]}
            assert all(v > 0 for v in y.values())
            assert all(co[c] + sum(v * D[i][c] for i, v in y.items()) <= 0 for c in range(r)) and c0 + sum(v * d[i] for i, v in y.items()) == obj[0], "bad dual certificate"
        res.append((st, obj[0] if st == "optimal" else None))
        N[:], B[:] = N0, B0
    return "feasible", res, pt

# ------------------------------------------------------------------------------------------------ one target
def fr(x): return Fr(int(x.numerator()), int(x.denominator()))

def test(S, C, m, mp, strict=True, ranges=True, eq_only=False):
    """S: Space; C = S.rows(k).  Conditions min L >= m, min L' >= mp (strict: both minima attained).
    Returns dict(status=...).  status: 'eq' (equalities inconsistent), 'lp' (no non-negative solution),
    'neg' (unique solution has a negative coefficient), 'notmin' (minima cannot both be attained),
    'int' (no even-integral solution), 'ok'."""
    T = S.T; ja, jb = m // 2, mp // 2
    capped = ja > T or jb > T
    idx = list(range(min(ja, T))) + [T + j for j in range(min(jb, T))]
    E = pari.matrix(len(idx), len(C), [C[c][i] for i in idx for c in range(len(C))])
    h = pari.matrix(len(idx), 1, [1 if i in (0, T) else 0 for i in idx])[0]
    c0 = pari.matinverseimage(E, h)
    if len(c0) == 0: return dict(status="eq")
    if eq_only: return dict(status="eq_ok")
    Nk = pari.matker(E); r = len(Nk)
    base = C * c0
    out = dict(free=r, capped=capped)
    ia = ja if ja < T else None; ib = T + jb if jb < T else None
    if r == 0:
        vals = [fr(x) for x in base]
        if min(vals) < 0: return dict(out, status="neg")
        if strict and ((ia is not None and vals[ia] == 0) or (ib is not None and vals[ib] == 0)): return dict(out, status="notmin")
        if any(v.denominator != 1 or (v.numerator % 2 and j not in (0, T)) for j, v in enumerate(vals)): return dict(out, status="int")
        ka = int(vals[ia]) if ia is not None else None; kb = int(vals[ib]) if ib is not None else None
        return dict(out, status="ok", kiss=[ka, ka], kiss_dual=[kb, kb], next=[int(vals[ia + 1]), int(vals[ib + 1])] if ia is not None and ib is not None and ia + 1 < T and ib + 1 < 2 * T else None)
    R = C * Nk                                             # 2T x r
    rws = [int(x) - 1 for x in pari.matindexrank(R)[0]]
    P = pari.matrix(r, r, [R[c][i] for i in rws for c in range(r)])
    Dp = R * P ** (-1)
    bP = pari.matrix(r, 1, [base[i] for i in rws])[0]
    dp = base - Dp * bP
    D = [[fr(Dp[c][i]) for c in range(r)] for i in range(2 * T)]; d = [fr(dp[i]) for i in range(2 * T)]
    zs = set(rws)
    cons = [i for i in range(2 * T) if i not in zs and (any(D[i]) or d[i] < 0)]
    if any(d[i] < 0 and not any(D[i]) for i in cons): return dict(out, status="lp")
    Dc = [D[i] for i in cons]; dc = [d[i] for i in cons]
    tgt = [i for i in (ia, ib) if i is not None]
    if strict:
        for i in tgt: Dc.append(D[i]); dc.append(d[i] - 2)
    objs = []
    if ranges:
        for i in tgt: objs += [(D[i], d[i]), ([-x for x in D[i]], -d[i])]
    st, res, pt = lp_multi(Dc, dc, objs or [([Fr(0)] * r, Fr(0))])
    if st == "infeasible":
        if not strict: return dict(out, status="lp")
        st2 = test(S, C, m, mp, strict=False, ranges=False)["status"]
        return dict(out, status="lp" if st2 == "lp" else "notmin")
    out["status"] = "ok"
    # congruences: z = 2u, all rows j >= 1 even integers
    rows_i = [i for i in range(2 * T) if i not in (0, T)]
    den = 1
    for i in rows_i:
        for x in D[i] + [d[i] / 2]: den = den * x.denominator // pari.gcd(den, x.denominator).__int__()
    M = pari.matrix(len(rows_i), r, [int(D[i][c] * den) for i in rows_i for c in range(r)])
    rhs = pari.matrix(len(rows_i), 1, [int(-d[i] / 2 * den) for i in rows_i])[0]
    sol = pari.matsolvemod(M, den, rhs, 1)
    cong = None
    if sol.type() == "t_INT": return dict(out, status="int")
    u0 = [int(x) for x in sol[0]]; U = sol[1]
    cong = []
    for i in tgt:
        v0 = 2 * sum(D[i][c] * u0[c] for c in range(r)) + d[i]
        g = Fr(0)
        for col in range(len(U)):
            x = 2 * sum(D[i][c] * int(U[col][c]) for c in range(r))
            g = Fr(int(pari.gcd(pari(g.numerator) * x.denominator, pari(x.numerator) * g.denominator)), g.denominator * x.denominator) if (g or x) else Fr(0)
        assert v0.denominator == 1 and g.denominator == 1
        g = abs(int(g)); cong.append([int(v0) % g if g else int(v0), g])
    out["cong"] = cong
    if ranges:
        rng = []
        for q, i in enumerate(tgt):
            hi = res[2 * q]; lo = res[2 * q + 1]
            hi = None if hi[0] != "optimal" else hi[1]; lo = None if lo[0] != "optimal" else -lo[1]
            # tighten to the congruence class
            v, g = cong[q]
            if g == 0: lo_i = hi_i = v if (lo is None or lo <= v) and (hi is None or v <= hi) else None
            else:
                lo_i = None if lo is None else (-((-(lo.numerator) // lo.denominator)))            # ceil
                hi_i = None if hi is None else hi.numerator // hi.denominator
                if lo_i is not None: lo_i += (v - lo_i) % g
                if hi_i is not None: hi_i -= (hi_i - v) % g
            if lo_i is not None and hi_i is not None and lo_i > hi_i: return dict(out, status="int")
            if g == 0 and lo_i is None: return dict(out, status="int")
            rng.append([lo_i, hi_i])
        out["kiss"] = rng[0] if ia is not None else None
        out["kiss_dual"] = rng[-1] if ib is not None else None
    return out

def allowed_k(p, n):
    """det p^k genera of even lattices of rank n = 0 mod 8 with p L^* < L and L^*(p) even (oddity formula):
    p = 2: k even;  p = 3 mod 4: k even;  p = 1 mod 4: all k."""
    assert n % 8 == 0
    return [k for k in range(n + 1) if k % 2 == 0 or p % 4 == 1]

def run_level(p, n=72, verbose=True):
    t0 = time.time()
    spaces = {}
    targets, log = [], {}
    for k in [k for k in allowed_k(p, n) if 2 * k <= n]:
        par = k % 2
        if par not in spaces: spaces[par] = Space(p, n, par, verbose=verbose)
        S = spaces[par]; C = S.rows(k); T = S.T
        cap = None; tested = []
        m = 2
        while True:
            if test(S, C, m, 2, eq_only=True)["status"] == "eq": break       # a_0 = 1, a_j = 0 (2j < m) already inconsistent
            mp = -(-(n * p) // m); mp += mp % 2
            while cap is None or mp < cap:
                res = test(S, C, m, mp)
                tested.append([m, mp, res["status"]])
                if res["status"] in ("eq", "lp", "neg"): cap = mp; break
                if res["status"] == "ok":
                    g1 = m / p ** (k / n); g2 = (mp / p) * p ** (k / n)
                    targets.append(dict(k=k, m=m, mp=mp, free=res["free"], kiss=res["kiss"], kiss_dual=res["kiss_dual"],
                                        cong=res.get("cong"), gamma=g1, gamma_dual=g2, capped=res["capped"]))
                    if verbose: print("   NOT EXCLUDED: k=%d m=%d m'=%d free=%d kiss=%s kiss'=%s gamma=%.4f gamma*=%.4f" % (k, m, mp, res["free"], res["kiss"], res["kiss_dual"], g1, g2), flush=True)
                mp += 2
            m += 2
        log[k] = dict(max_m_alone=m - 2, tested=tested)
        if verbose: print("p=%d k=%d: linear conditions alone allow min L <= %d; %d pairs tested; %.0fs" % (p, k, m - 2, len(tested), time.time() - t0), flush=True)
    return dict(p=p, n=n, T=spaces[0].T, sturm=spaces[0].sturm,
                spaces={str(par): dict(dim=S.dim, spanned=len(S.basis), full=S.full, W_relations_checked=S.nchk, basis=S.names) for par, S in spaces.items()},
                allowed_k=allowed_k(p, n), targets=targets, log={str(k): v for k, v in log.items()})

# ------------------------------------------------------------------------------------------------ validation
def validate():
    sys.path.insert(0, os.path.join(HERE, ".."))
    def one(p, n, k, m, mp, kiss, name):
        S = Space(p, n, k % 2, verbose=False); res = test(S, S.rows(k), m, mp)
        ok = res["status"] == "ok" and res["kiss"][0] <= kiss <= res["kiss"][1]
        print("%-44s p=%d n=%d k=%d (m,m')=(%d,%d): %s free=%s kiss=%s kiss'=%s  expected %d  -> %s" % (name, p, n, k, m, mp, res["status"], res.get("free"), res.get("kiss"), res.get("kiss_dual"), kiss, "OK" if ok else "FAIL"), flush=True)
        assert ok and S.full
        return S, res
    one(2, 24, 0, 4, 8, 196560, "Leech / Leech(2)")
    one(3, 24, 0, 4, 12, 196560, "Leech / Leech(3)")
    one(2, 16, 8, 4, 4, 4320, "Barnes-Wall 16 (2-modular)")
    one(3, 12, 6, 4, 4, 756, "Coxeter-Todd K12 (3-modular)")
    one(3, 24, 12, 6, 6, 26208, "3-modular rank 24 min 6")
    one(2, 48, 0, 6, 12, 52416000, "P48 / P48(2)")
    S, res = one(5, 72, 36, 20, 20, 295069884480, "5-modular rank 72 min 20")
    from etype.theta import extremal_theta
    f, mn = extremal_theta(72, 5, S.T)
    C = S.rows(36); T = S.T
    E = pari.matrix(20, len(C), [C[c][i] for i in list(range(10)) + [T + j for j in range(10)] for c in range(len(C))])
    c0 = pari.matinverseimage(E, pari.matrix(20, 1, [1] + [0] * 9 + [1] + [0] * 9)[0]); vals = [int(x) for x in C * c0]
    assert vals[:T] == f and vals[T:] == f; print("   all %d coefficients agree with etype.theta.extremal_theta(72,5) for both L and L^*(5)" % T)
    for p in (2, 3, 5, 7, 11, 13):
        one(p, 72, 0, 8, 8 * p, 6218175600, "Gamma72 / Gamma72(%d)" % p)
    for p in (5, 13):                                       # quadratic-character spaces (odd k)
        assert Space(p, 72, 1, verbose=True).full
    lp_selftest()
    print("validation passed")

def lp_selftest(trials=300):
    """lp_multi against the independent exact simplex scripts/_exact_lp.lp_max on random small LPs"""
    sys.path.insert(0, HERE)
    from _exact_lp import lp_max
    rng = random.Random(7); cnt = {}
    for _ in range(trials):
        r = rng.randint(1, 4); m = rng.randint(1, 7)
        D = [[rng.randint(-4, 4) for _ in range(r)] for _ in range(m)]; d = [rng.randint(-6, 6) for _ in range(m)]
        c = [rng.randint(-3, 3) for _ in range(r)]
        st, res, pt = lp_multi(D, d, [(c, 5)])
        A = D + [[int(i == j) for j in range(r)] for i in range(r)]; b = d + [0] * r
        st2, val2, _ = lp_max(c, A, b)
        mine = "infeasible" if st == "infeasible" else res[0][0]
        assert mine == st2, (D, d, c, mine, st2)
        if mine == "optimal": assert res[0][1] == val2 + 5, (D, d, c)
        if st != "infeasible": assert all(x >= 0 for x in pt) and all(sum(a * x for a, x in zip(row, pt)) + q >= 0 for row, q in zip(D, d))
        cnt[mine] = cnt.get(mine, 0) + 1
    print("   LP self-test against _exact_lp.lp_max:", cnt)

# ------------------------------------------------------------------------------------------------ report
def fmt_range(r):
    if r is None: return "?"
    lo, hi = r
    if lo == hi: return "%d" % lo
    return "%s .. %s" % ("?" if lo is None else "%.6g" % lo if lo > 10 ** 15 else lo, "unbounded" if hi is None else "%.6g" % hi if hi > 10 ** 15 else hi)

def report(data):
    L = ["# Theta-series targets for rank 72, prime level p (exact)", "",
         "Generated by `scripts/theta_targets72.py` (see its docstring for the method); data in `theta_targets72.json`.", "",
         "L even of rank 72, p L^* < L, det L = p^k, L' = L^*(p), m = min L, m' = min L' = p min L^*; requirement m m' >= 72 p",
         "(i.e. min L min L^* >= 72).  gamma(L) = m / p^(k/72), gamma(L^*) = (m'/p) p^(k/72); gamma(Gamma72) = 8, and every",
         "target has gamma(L) gamma(L^*) = m m'/p >= 72 (geometric mean >= 8.485).", "",
         "Only k <= 36 is listed; (k, m, m') <-> (72 - k, m', m) by L <-> L^*(p).", "",
         "**Status of the statements.**  Every triple (k, m, m') with m m' >= 72p and k admissible that is NOT in a table below is",
         "*proved impossible*: either the linear conditions on theta_L in M_36(Gamma_0(p), chi^k) (full space, dimension",
         "verified) are inconsistent, or the exact rational LP has no solution with all coefficients of theta_L and theta_L'",
         "up to q^(T-1) non-negative, or no solution has even integral coefficients.  The listed triples are only *not excluded*",
         "by these necessary conditions; no existence is claimed.  Kissing ranges are exact LP optima intersected with the",
         "congruence class forced by integrality (they are necessary ranges, not sharp).", ""]
    allt = sorted(((max(t["gamma"], t["gamma_dual"]), p, t) for p in data for t in data[p]["targets"]), key=lambda x: (x[0], int(x[1]), x[2]["k"]))
    L += ["## Summary: smallest density jump over Gamma72 (all levels done so far: %s)" % ", ".join(str(p) for p in sorted(int(x) for x in data)), "",
          "Levels with no surviving target (non-existence proved): %s." % (", ".join(str(p) for p in sorted(int(x) for x in data) if not data[str(p)]["targets"]) or "none"), "",
          "The 12 targets with the smallest max(gamma(L), gamma(L^*)) (mirror images k > 36 not repeated):", "",
          "| p | k | m | m' | gamma(L) | gamma(L^*) | max gamma / 8 | free | kiss(L) | kiss(L^*) |", "|---|---|---|---|---|---|---|---|---|---|"]
    for g, p, t in allt[:12]:
        L.append("| %s | %d | %d | %d | %.4f | %.4f | %.4f | %d | %s | %s |" % (p, t["k"], t["m"], t["mp"], t["gamma"], t["gamma_dual"], g / 8, t["free"], fmt_range(t["kiss"]), fmt_range(t["kiss_dual"])))
    L.append("")
    for p in sorted(int(x) for x in data):
        R = data[str(p)]
        L += ["## p = %d" % p, "",
              "admissible k: %s.  Sturm bound %d, coefficients tested to q^%d." % ("all" if p % 4 == 1 else "even", R["sturm"], R["T"] - 1)]
        for par, s in sorted(R["spaces"].items()):
            L.append("chi^%s: dim M_36 = %d, spanned %d (%s), %d surplus relations confirmed W-consistent." % (par, s["dim"], s["spanned"], "FULL SPACE" if s["full"] else "**NOT FULL**", s["W_relations_checked"]))
        L.append("")
        if not R["targets"]:
            L += ["**No target survives: no even lattice of rank 72 and level %d has min L min L^* >= 72 (proof).**" % p, ""]
        else:
            L += ["| k | m | m' | free | kiss(L) | kiss(L^*) | gamma(L) | gamma(L^*) | max gamma / 8 |", "|---|---|---|---|---|---|---|---|---|"]
            for t in sorted(R["targets"], key=lambda t: (max(t["gamma"], t["gamma_dual"]), t["k"])):
                L.append("| %d | %d | %d | %d | %s | %s | %.4f | %.4f | %.4f |" % (t["k"], t["m"], t["mp"], t["free"], fmt_range(t["kiss"]), fmt_range(t["kiss_dual"]), t["gamma"], t["gamma_dual"], max(t["gamma"], t["gamma_dual"]) / 8))
            L.append("")
    open(OUT_MD, "w").write("\n".join(L))

if __name__ == "__main__":
    arg = sys.argv[1] if len(sys.argv) > 1 else "validate"
    if arg == "validate": validate()
    elif arg == "report": report(json.load(open(OUT_JSON))); print("wrote", OUT_MD)
    else:
        p = int(arg); assert p in SMALL
        res = run_level(p)
        data = json.load(open(OUT_JSON)) if os.path.exists(OUT_JSON) else {}
        data[str(p)] = res
        json.dump(data, open(OUT_JSON, "w"), indent=1); report(data)
        print("p=%d: %d targets not excluded; wrote %s and %s" % (p, len(res["targets"]), OUT_JSON, OUT_MD))
