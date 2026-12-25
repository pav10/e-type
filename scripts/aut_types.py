#!/usr/bin/env python3
"""Types of automorphisms of prime order q of the prime-level theta-series targets of rank n (n = 72: PLAN 8.26/8.29,
n = 92: PLAN 8.32), after Nebe, "Automorphisms of extremal unimodular lattices in dimension 72" (arXiv:1409.8473), §3.
Generalises scripts/aut_types72.py (unchanged); at n = 72 this script reproduces results/aut_types72.md byte for byte.

Setting.  L even of rank n, p L^* < L, det L = p^k, min L >= m, min L^* >= m'/p (p = 1: L unimodular).
sigma in Aut(L) of prime order q, F = L ∩ ker(sigma - 1) (rank n1), Z = L ∩ F^perp (a Z[zeta_q]-lattice of rank nq),
n = n1 + (q - 1) nq, [L : F + Z] = q^s.  Type: q-(nq, n1)-s.  Write det F = q^s p^kF, det Z = q^s p^kZ.

Necessary conditions implemented (proofs in results/aut_types72.md and results/aut_types92.md, "Lemmas"):
  A  s <= min(n1, nq); kF + kZ = k, 0 <= kF <= n1, 0 <= kZ <= (q-1) nq.
  B  q odd, q != p:  s = nq (mod 2).           q = p odd:  kZ + s = nq (mod 2).       q = 2 (p odd): s = n1 = nq (mod 2).
  C  q != p, q odd: kZ = f * sum a_P (0 <= a_P <= nq) with f = ord_q(p), and a_P = a_conj(P): if f is odd, 2f | kZ.
  D  q != p, q odd, s = 0, f even: kZ/f = (nq/2)(q-1)/2 (mod 2)   (norm-residue symbol of det of the Hermitian form).
  E  q != p, p, q odd: the genus of even lattices of rank n1 with discriminant group F_q^s + F_p^kF exists (oddity formula).
  H  Hermite: with G = F or Z, N = rank, kG:   m <= gamma_N (q^s p^kG)^(1/N)   and   m'/p <= gamma_N (q^s p^-kG)^(1/N)
     (the second is for L^* ∩ QG, of determinant q^s p^-kG and minimum >= m'/p).
     gamma_N <= exact value (N <= 8, N = 24), Cohn-Elkies (9 <= N <= 36, table of math/0110009, m = 6), Levenshtein (N > 36).
  T  q odd: theta_F = theta_L (mod q) coefficientwise, same for L^*(p) and (L^* ∩ QF)(p).
     T0: n1 = 0 needs all coefficients = 0 mod q.  Unique theta series: gcd test.  Non-unique theta series (n = 92): the
         integral affine family {a0 + G t : t in Z^r} of all pairs (theta_L, theta_L*(p)) with the prescribed leading terms
         and even integral coefficients (positivity ignored) must contain a member = 0 mod q off the constant terms
         (matsolvemod; exact).  Same with modulus lcm(2, m) for sigma of order m with characteristic polynomial a power of Phi_m.
     T1 (unique theta series only): the number of vectors of norm <= R of F is >= 1 + sum of the least even residues, and
         <= (1 + 2 sqrt(R/m))^n1 (ball packing); for n1 <= 8 the number of minimal vectors is <= the lattice kissing number.

Also: exact L-values / masses of the Hermitian genera of the surviving types of Hermitian rank <= 2 (and, at n = 72, of
the fixed-point-free types), and the cyclotomic fields Q(zeta_m), phi(m) = n or n/2, over which a target can be a
Hermitian lattice of rank 1 or 2.

Usage:  python3 scripts/aut_types.py 72 [OUT]   (a few seconds; = scripts/aut_types72.py; writes OUT, default
                                                 SCRATCH/aut_types72.md, and asserts equality with results/aut_types72.md)
        python3 scripts/aut_types.py 92         (all 865 rank-92 targets of results/theta_targets_map.json; writes
                                                 results/aut_types92.md)
"""
import sys, os, math, itertools, json
from fractions import Fraction as Fr
import cypari2

pari = cypari2.Pari()
pari.allocatemem(10 ** 9, silent=True)
HERE = os.path.dirname(os.path.abspath(__file__))
OUT_MD = os.path.join(HERE, "..", "results", "aut_types72.md")
OUT_MD92 = os.path.join(HERE, "..", "results", "aut_types92.md")
MAP_JSON = os.path.join(HERE, "..", "results", "theta_targets_map.json")
SCRATCH = "/tmp/claude-0/s/163932664219/scratchpad/agentI"

# ------------------------------------------------------------------------------------------------ Hermite bounds
CE = {9: 0.05900, 10: 0.05804, 11: 0.05932, 12: 0.06279, 13: 0.06870, 14: 0.07750, 15: 0.08999, 16: 0.10738, 17: 0.13150,
      18: 0.16503, 19: 0.21202, 20: 0.27855, 21: 0.37389, 22: 0.51231, 23: 0.71601, 25: 1.48001, 26: 2.18614, 27: 3.28537,
      28: 5.02059, 29: 7.79782, 30: 12.30390, 31: 19.71397, 32: 32.06222, 33: 52.90924, 34: 88.55925, 35: 150.29783,
      36: 258.54994}            # Cohn-Elkies, Table 3: upper bounds for the centre density (5 digits; 1e-5 added below)
EXACT_POW = {1: Fr(1), 2: Fr(4, 3), 3: Fr(2), 4: Fr(4), 5: Fr(8), 6: Fr(64, 3), 7: Fr(64), 8: Fr(256)}   # gamma_n^n
KISS_LATTICE = {1: 2, 2: 6, 3: 12, 4: 24, 5: 40, 6: 72, 7: 126, 8: 240}                                  # Watson

def levenshtein_gamma(n):
    """gamma_n <= 4 delta^(2/n), delta <= j_{n/2}^n / (4^n Gamma(n/2+1) pi^(n/2))  (Levenshtein 1979)."""
    j = float(pari.besseljzero(Fr(n, 2), 1))
    logdelta = n * math.log(j) - n * math.log(4) - math.lgamma(n / 2 + 1) - (n / 2) * math.log(math.pi)
    return 4 * math.exp(2 * logdelta / n)

def blichfeldt_gamma(n):
    return (2 / math.pi) * math.exp((2 / n) * math.lgamma(2 + n / 2))

_G = {}
def gamma_ub(n):
    if n not in _G:
        if n in EXACT_POW: _G[n] = float(EXACT_POW[n]) ** (1 / n)
        elif n == 24: _G[n] = 4.0
        elif n in CE: _G[n] = 4 * (CE[n] + 1e-5) ** (2 / n)
        else: _G[n] = min(levenshtein_gamma(n), blichfeldt_gamma(n))
    return _G[n]

# ------------------------------------------------------------------------------------------------ arithmetic
def is_prime(x): return x > 1 and all(x % d for d in range(2, int(x ** 0.5) + 1))
def legendre(a, r):
    a %= r
    if a == 0: return 0
    return 1 if pow(a, (r - 1) // 2, r) == 1 else -1
def order(p, q):
    f, x = 1, p % q
    while x != 1: x = x * p % q; f += 1
    return f

_EGE = {}
def even_genus_exists(n, comps):
    key = (n, tuple(comps))
    if key not in _EGE: _EGE[key] = _even_genus_exists(n, comps)
    return _EGE[key]

def _even_genus_exists(n, comps):
    """even positive definite lattice of rank n with discriminant group sum of F_r^a, (r, a) in comps, r odd primes?
    Conway-Sloane: local symbols 1^(e0 (n-a)) r^(e1 a); e0 e1 = (unit part of det / r); oddity formula
    n + sum_r [a (r-1) + 4 [e1 = -1]] = 0 mod 8 (2-adic symbol of type II has oddity 0); det (-1)^(n/2) = 1 mod 4."""
    comps = [(r, a) for r, a in comps if a > 0]
    if n == 0: return not comps
    if n % 2: return False
    if any(a > n for r, a in comps): return False
    det = 1
    for r, a in comps: det *= r ** a
    if (det * (-1) ** (n // 2)) % 4 != 1: return False
    def rec(i, exc):
        if i == len(comps): return (n + exc) % 8 == 0
        r, a = comps[i]
        u = legendre(det // r ** a, r)
        for e1 in (1, -1):
            e0 = u * e1
            if a == n and e0 == -1: continue
            if rec(i + 1, exc + a * (r - 1) + (4 if e1 == -1 else 0)): return True
        return False
    return rec(0, 0)

def least_even_residue(a, q):
    r = a % q
    return r if r % 2 == 0 else r + q

# ------------------------------------------------------------------------------------------------ theta series
def mul(a, b, T):
    c = [0] * T
    for i, x in enumerate(a):
        if x:
            for j in range(T - i):
                if b[j]: c[i + j] += x * b[j]
    return c
def power(a, e, T):
    r = [1] + [0] * (T - 1)
    for _ in range(e): r = mul(r, a, T)
    return r
def sigma(n, e): return sum(d ** e for d in range(1, n + 1) if n % d == 0)

def extremal_level1(n, T):
    """the extremal theta series of weight n/2, level 1 (24 | n): coefficients a_0..a_{T-1}, exponent = norm/2"""
    E4 = [1] + [240 * sigma(i, 3) for i in range(1, T)]
    D = [0] + [int(x) for x in pari("(T)->Vec(eta('q+O('q^T))^24)")(T)][:T - 1]
    w = n // 2; J = w // 12
    basis = [mul(power(E4, (w - 12 * j) // 4, T), power(D, j, T), T) for j in range(J + 1)]
    c = [Fr(0)] * (J + 1); c[0] = Fr(1)
    for j in range(1, J + 1):                      # basis[j] = q^j + ...
        c[j] = -sum(c[i] * basis[i][j] for i in range(j))
    f = [sum(c[i] * basis[i][t] for i in range(J + 1)) for t in range(T)]
    assert all(x.denominator == 1 for x in f)
    return [int(x) for x in f]

def target_thetas(p, k, m, mp):
    """(theta_L, theta_L') for a target of results/theta_targets72 with a unique theta series (p = 5)"""
    sys.path.insert(0, HERE)
    import theta_targets72 as tt
    S = tt.Space(p, 72, k % 2, verbose=False); C = S.rows(k); T = S.T
    idx = list(range(m // 2)) + [T + j for j in range(mp // 2)]
    E = tt.pari.matrix(len(idx), len(C), [C[c][i] for i in idx for c in range(len(C))])
    h = tt.pari.matrix(len(idx), 1, [1 if i in (0, T) else 0 for i in idx])[0]
    assert int(tt.pari.matrank(E)) == len(C), "theta series not unique"
    c0 = tt.pari.matinverseimage(E, h); vals = [int(x) for x in C * c0]
    return vals[:T], vals[T:]

pari("""atfam(C, c0, Nk, T) = { my(base = C * c0, r = #Nk, R, rws, P, D, d, rows, Dr, h, den, sol);
  if(r == 0, return([base, matrix(2 * T, 0)]));
  R = C * Nk; rws = matindexrank(R)[1];
  P = matrix(r, r, i, j, R[rws[i], j]); D = R * P^(-1);
  d = base - D * vectorv(r, i, base[rws[i]]);
  rows = select(i -> i != 1 && i != T + 1, [1 .. 2 * T]);
  Dr = matrix(#rows, r, i, j, D[rows[i], j]); h = vectorv(#rows, i, d[rows[i]] / 2);
  den = denominator(concat(Dr, h)); sol = matsolvemod(Dr * den, den, -h * den, 1);
  if(type(sol) == "t_INT", return(0));
  [2 * D * sol[1] + d, 2 * D * sol[2]] }""".replace("\n", " "))
pari("""atsolv(a0, G, M, T) = { my(rows = select(i -> i != 1 && i != T + 1, [1 .. 2 * T]), Gr, ar);
  ar = vectorv(#rows, i, a0[rows[i]]);
  if(matsize(G)[2] == 0, return(content(ar) % M == 0));
  Gr = matrix(#rows, matsize(G)[2], i, j, G[rows[i], j]);
  type(matsolvemod(Gr, M, -ar)) != "t_INT" }""".replace("\n", " "))

_SPACES = {}
def target_family(p, n, k, m, mp):
    """All pairs (theta_L, theta_L*(p)) of a target (p; k; m, m') of results/theta_targets_map.json with the prescribed
    leading terms and even integral coefficients a_j, b_j (j >= 1) up to q^(T-1): the affine lattice {a0 + G t, t in Z^r'}
    (positivity is ignored).  Returns dict(T, free, a0, G, A, B); A, B = the two series if the theta series is unique."""
    sys.path.insert(0, HERE)
    import theta_targets as th
    tt = th.tt
    if (p, n, k % 2) not in _SPACES: _SPACES[(p, n, k % 2)] = tt.Space(p, n, k % 2, verbose=False)
    S = _SPACES[(p, n, k % 2)]; C = S.rows(k); T = S.T
    idx = list(range(m // 2)) + [T + j for j in range(mp // 2)]
    E = pari.matrix(len(idx), len(C), [C[c][i] for i in idx for c in range(len(C))])
    h = pari.matrix(len(idx), 1, [1 if i in (0, T) else 0 for i in idx])[0]
    c0 = pari.matinverseimage(E, h); assert len(c0)
    Nk = pari.matker(E); r = len(Nk)
    res = pari("atfam")(C, c0, Nk, T)
    assert res.type() != "t_INT", "no even integral member"
    a0, G = res[0], res[1]
    fam = dict(T=T, free=r, a0=a0, G=G, A=None, B=None)
    if r == 0:
        vals = [int(x) for x in a0]
        fam["A"], fam["B"] = vals[:T], vals[T:]
    return fam

def fam_solvable(fam, M):
    """is there a member of the integral family with all coefficients a_j, b_j (j >= 1) divisible by M?"""
    key = ("solv", M)
    if key not in fam: fam[key] = bool(int(pari("atsolv")(fam["a0"], fam["G"], M, fam["T"])))
    return fam[key]

def fam_row(fam, i):
    """(residue, modulus) of the coefficient in row i over the family (modulus 0: constant)"""
    a = int(fam["a0"][i]); G = fam["G"]
    g = 0
    for j in range(len(G)): g = math.gcd(g, int(G[j][i]))
    return (a % g if g else a, g)

# ------------------------------------------------------------------------------------------------ the analysis
class Target:
    def __init__(self, name, n, p, k, m, mp, A=None, B=None):
        self.name, self.n, self.p, self.k, self.m, self.mp, self.A, self.B = name, n, p, k, m, mp, A, B
        self.mdual = Fr(mp, p)                       # lower bound for min L^*

D_ODD = [False]          # Lemma D for odd f (all primes over p split in K/K+): (nq/2)(q-1)/2 even.  Off for n = 72 (reproduction).
MARGIN = [9.0]                                       # smallest log-margin of a Hermite exclusion (reported)
TIES = []                                            # equalities up to rounding (treated as allowed)
def hermite_fail(t, N, q, s, kG):
    """None, or 'H' / 'H*' if a lattice of rank N, det q^s p^kG, min >= m (resp. its partner of det q^s p^-kG, min >= m'/p) violates gamma_N"""
    if N == 0: return None
    lg = math.log(gamma_ub(N))
    a = math.log(t.m) - (s * math.log(q) + kG * math.log(t.p)) / N - lg
    b = math.log(float(t.mdual)) - (s * math.log(q) - kG * math.log(t.p)) / N - lg
    for x in (a, b):
        if x > 1e-9: MARGIN[0] = min(MARGIN[0], x)
        elif x > -1e-9: TIES.append((t.name, N, q, s, kG))
    if a > 1e-9: return "H"
    if b > 1e-9: return "H*"
    return None

def theta_fail(t, q, n1):
    """T0 / T1 (q odd).  Returns None or a reason string."""
    if q == 2: return None
    if t.A is None:
        fam = getattr(t, "fam", None)
        if fam is None or n1: return None
        if not fam_solvable(fam, q): return "T0: no integral theta series of the family is 0 mod %d" % q
        return None
    for f, mn, tag in ((t.A, t.m, ""), (t.B, t.mp, "*")):
        T = len(f)
        if n1 == 0:
            for j in range(1, T):
                if f[j] % q: return "T0%s: coefficient of norm %d is not 0 mod %d" % (tag, 2 * j, q)
            continue
        r0 = least_even_residue(f[mn // 2], q)
        if n1 in KISS_LATTICE and r0 > KISS_LATTICE[n1]: return "T1%s: %d minimal vectors in rank %d" % (tag, r0, n1)
        cnt = 1
        for j in range(1, T):
            cnt += least_even_residue(f[j], q)
            if cnt > (1 + 2 * math.sqrt(2 * j / mn)) ** n1 * (1 + 1e-12): return "T1%s: %d vectors of norm <= %d in rank %d" % (tag, cnt, 2 * j, n1)
    return None

def analyse(t, q, use_theta=True):
    """dict (nq, n1) -> dict(ok = {s: [kF, ...]}, why = reason string for the exclusion)"""
    n, p, k = t.n, t.p, t.k
    out = {}
    f = order(p, q) if (p != 1 and q != p) else 1
    for nq in range(1, n // (q - 1) + 1):
        n1 = n - (q - 1) * nq; N = (q - 1) * nq
        ok = {}; st = set(); hm = set()
        th = theta_fail(t, q, n1) if use_theta else None
        for s in range(0, min(n1, nq) + 1):
            for kF in range(max(0, k - N), min(n1, k) + 1):
                kZ = k - kF
                if q == 2:
                    if (s - n1) % 2 or (s - nq) % 2: st.add("B"); continue
                elif q == p:
                    if (kZ + s - nq) % 2 or n1 % 2: st.add("B"); continue
                else:
                    if (s - nq) % 2 or n1 % 2: st.add("B"); continue
                if q != p and q != 2 and p != 1:
                    if kZ % f or (f % 2 and kZ % (2 * f)) or kZ // f > (q - 1) // f * nq: st.add("C"); continue
                if q != p and q != 2 and s == 0:
                    if (f % 2 == 0 or p == 1) and ((kZ // f if p != 1 else 0) - (nq // 2) * ((q - 1) // 2)) % 2: st.add("D"); continue
                    if D_ODD[0] and f % 2 == 1 and p != 1 and ((nq // 2) * ((q - 1) // 2)) % 2: st.add("D"); continue
                if q != 2 and q != p and (p == 1 or p % 2):
                    if not even_genus_exists(n1, [(q, s)] + ([(p, kF)] if p != 1 else [])): st.add("E"); continue
                st.add("pass")
                h = hermite_fail(t, n1, q, s, kF)
                if h: hm.add(h + "(F)"); continue
                h = hermite_fail(t, N, q, s, kZ)
                if h: hm.add(h + "(Z)"); continue
                hm.add("pass")
                if th: continue
                ok.setdefault(s, []).append(kF)
        if ok: why = None
        elif "pass" not in st: why = "structure (%s)" % ",".join(sorted(st)) if st else "structure (A)"
        elif "pass" not in hm: why = "Hermite [%s]" % ", ".join(sorted(x.replace("H*(F)", "L*∩QF").replace("H*(Z)", "L*∩QZ").replace("H(F)", "F").replace("H(Z)", "Z") for x in hm))
        else: why = "theta (%s)" % th
        out[(nq, n1)] = dict(ok=ok, why=why)
    return out

def primes_for(n): return [q for q in range(2, n + 2) if is_prime(q)]

def survivors(t, use_theta=True, qs=None):
    res = {}
    for q in (qs or primes_for(t.n)):
        for (nq, n1), d in analyse(t, q, use_theta).items():
            for s, kFs in d["ok"].items(): res[(q, nq, n1, s)] = kFs
    return res

def fmt_list(v):
    v = sorted(v); out = []; i = 0
    while i < len(v):
        j = i
        while j + 1 < len(v) and v[j + 1] == v[j] + 1: j += 1
        out.append("%d" % v[i] if i == j else "%d–%d" % (v[i], v[j])); i = j + 1
    return ",".join(out)

def table(t, out):
    P = out.append
    P("### %s" % t.name); P("")
    P("n = %d, p = %d, k = %d, min L ≥ %d, min L* ≥ %s%s." % (t.n, t.p, t.k, t.m, t.mdual, "" if t.A is not None else "  (test T not applied: the theta series is not unique)")); P("")
    P("| q | ord_q(p) | surviving types q-(n_q, n_1)-s [possible k_F] | excluded n_q: test that excludes every (s, k_F) |"); P("|---|---|---|---|")
    for q in primes_for(t.n):
        an = analyse(t, q)
        f = order(t.p, q) if (t.p != 1 and q != t.p) else "–"
        surv, exc = [], {}
        for (nq, n1), d in sorted(an.items()):
            if d["ok"]: surv.append("; ".join("%d-(%d,%d)-%d [%s]" % (q, nq, n1, s, fmt_list(kFs)) for s, kFs in sorted(d["ok"].items())))
            else: exc.setdefault(d["why"], []).append(nq)
        P("| %d | %s | %s | %s |" % (q, f, "<br>".join(surv) if surv else "**none**", "<br>".join("%s: %s" % (fmt_list(v), key) for key, v in sorted(exc.items(), key=lambda kv: kv[1])) or "–"))
    P("")

def theta_gcd_check(t):
    """odd primes dividing all theta coefficients  ==  odd primes q with a fixed-point-free type passing A-E and H (cross-validation of C, D)"""
    g = 0
    for x in t.A[1:] + t.B[1:]: g = math.gcd(g, x)
    sv = survivors(t, use_theta=False)
    fpf = sorted(q for (q, nq, n1, s) in sv if n1 == 0 and q > 2)
    div = sorted(q for q in primes_for(t.n) if q > 2 and g % q == 0)
    assert fpf == div, (t.name, fpf, div)
    return g, fpf

# ------------------------------------------------------------------------------------------------ checks on known lattices
def self_checks(out):
    P = out.append
    assert even_genus_exists(8, []) and not even_genus_exists(4, []) and even_genus_exists(2, [(3, 1)])
    assert even_genus_exists(4, [(5, 1)]) and even_genus_exists(6, [(3, 1)]) and not even_genus_exists(2, [(5, 1)])
    assert even_genus_exists(2, [(3, 1), (5, 1)]) and even_genus_exists(6, [(7, 5)]) and even_genus_exists(12, [(7, 10)])
    assert even_genus_exists(8, [(17, 4)]) and even_genus_exists(12, [(5, 11)]) and even_genus_exists(12, [(11, 6)])
    assert even_genus_exists(18, [(7, 9)]) and even_genus_exists(24, [(5, 12)]) and even_genus_exists(4, [(5, 2)])
    assert even_genus_exists(2, [(23, 1)]) and even_genus_exists(4, [(11, 2)]) and even_genus_exists(6, [(7, 3)]) and even_genus_exists(2, [(71, 1)])
    for m2 in range(1, 13):                      # 3-elementary: exists iff k = n/2 mod 2 (k = 0 or n needs 8 | n)
        for kk in range(0, 2 * m2 + 1):
            assert even_genus_exists(2 * m2, [(3, kk)]) == ((kk % 2 == m2 % 2) and not (kk in (0, 2 * m2) and m2 % 4)), (m2, kk)
    assert levenshtein_gamma(36) > gamma_ub(36) and gamma_ub(48) > 6 and gamma_ub(72) > 8 and abs(gamma_ub(8) - 2) < 1e-12
    T = 100
    leech = Target("Leech lattice (check)", 24, 1, 0, 4, 4, *(extremal_level1(24, T),) * 2)
    g72 = Target("Γ72, extremal even unimodular of rank 72 (check)", 72, 1, 0, 8, 8, *(extremal_level1(72, T),) * 2)
    assert leech.A[2] == 196560 and g72.A[4] == 6218175600
    known_leech = [(23, 1, 2, 1), (13, 2, 0, 0), (11, 2, 4, 2), (7, 4, 0, 0), (7, 3, 6, 3), (5, 6, 0, 0), (5, 5, 4, None), (5, 4, 8, None),
                   (3, 12, 0, 0), (3, 6, 12, None), (3, 9, 6, None), (3, 8, 8, None), (2, 24, 0, 0), (2, 8, 16, 8), (2, 16, 8, 8), (2, 12, 12, 12)]
    known_g72 = [(13, 6, 0, 0), (7, 12, 0, 0), (5, 18, 0, 0), (5, 12, 24, 12), (3, 24, 24, 24), (2, 48, 24, 24), (2, 36, 36, 36), (2, 24, 48, 24), (2, 72, 0, 0)]
    nebe = {37: [(2, 0, 0)], 19: [(4, 0, 0)], 13: [(6, 0, 0)], 7: [(12, 0, 0)],
            5: [(z, 72 - 4 * z, z) for z in range(9, 13)] + [(13, 20, 13), (13, 20, 11), (14, 16, 14), (14, 16, 12), (14, 16, 10), (16, 8, 8), (18, 0, 0)],
            3: [(z, 72 - 2 * z, None) for z in range(18, 24)] + [(24, 24, 24), (36, 0, 0)]}
    for t, known in ((leech, known_leech), (g72, known_g72)):
        sv = survivors(t)
        for q, nq, n1, s in known:
            assert [key for key in sv if key[:3] == (q, nq, n1) and (s is None or key[3] == s)], \
                "known automorphism type %s of %s is excluded: a lemma is wrong" % ((q, nq, n1, s), t.name)
        g, fpf = theta_gcd_check(t)
        P("* %s: all %d known types of elements of prime order survive every test.  gcd of the theta coefficients = %d = %s; its odd prime "
          "divisors are exactly the odd q with a fixed-point-free type passing A–E, H: %s." % (t.name, len(known), g, str(pari.factor(g)).replace("Mat", ""), fpf))
    sv = survivors(g72)
    def allowed(key):
        q, ty = key[0], key[1:]
        return q in nebe and any(a[:2] == ty[:2] and (a[2] is None or a[2] == ty[2]) for a in nebe[q])
    extra = sorted(key for key in sv if key[0] > 2 and not allowed(key))
    missing = sorted((q,) + a for q, lst in nebe.items() for a in lst if not [key for key in sv if key[0] == q and key[1:3] == a[:2] and (a[2] is None or key[3] == a[2])])
    assert not missing, missing
    P("* Γ72 against Nebe, Theorem 3.4 (odd q): every type allowed there survives here.  Types surviving here that Nebe excludes by further "
      "arguments (enumeration of the genus of F, Lemma 2.3, bounds for modular lattices, ideal lattices for q = 71; none of these is implemented "
      "here): %s." % ", ".join("%d-(%d,%d)-%d" % key for key in extra))
    P("")
    table(leech, out); table(g72, out)

# ------------------------------------------------------------------------------------------------ L-values and masses
pari.default("realprecision", 200)
_LPROD = pari("""(m,j,par)->my(r=1.,G,v,s,P=bernpol(j)); fordiv(m,f, if(f%4==2,next); G=znstar(f,1);
 forvec(a=vector(#G.cyc,i,[0,G.cyc[i]-1]), if(zncharconductor(G,a)!=f, next); if(zncharisodd(G,a)!=par, next);
   s=0; for(x=1,f, if(gcd(x,f)==1, v=chareval(G,a,x); s+=exp(2*Pi*I*v)*subst(P,'x,x/f)));
   r*=-f^(j-1)*s/j)); r""")
_LV = {}
def Lval(m, j):
    """exact rational: zeta_F(1-j) (j even) or L_F(1-j, chi) (j odd); F = Q(zeta_m)^+, chi the character of Q(zeta_m)/F.
    Product of -B_{j,psi}/j over the primitive characters psi of conductor dividing m with psi(-1) = (-1)^j."""
    if (m, j) not in _LV:
        r = _LPROD(m, j, j % 2)
        assert abs(pari.imag(r)) < pari("1e-150")
        r = pari.real(r); a = pari.bestappr(r, 10 ** 60)
        assert abs(pari(a) - r) < pari("1e-150")
        _LV[(m, j)] = Fr(int(a.numerator()), int(a.denominator()))
    return _LV[(m, j)]

def std_mass(m, n):
    """2^(1 - d n) prod_{j=1..n} |L_F(1-j, chi^j)|, d = phi(m)/2: mass of the genus of positive definite Hermitian Z[zeta_m]-lattices of
    rank n whose stabilisers are hyperspecial at all unramified places and, for m = q prime and n even, of symplectic type at the
    ramified prime (the lattices whose trace form is unimodular at q)."""
    d = int(pari.eulerphi(m)) // 2
    r = Fr(2, 2 ** (d * n))
    for j in range(1, n + 1): r *= abs(Lval(m, j))
    return r

def hminus(m):
    d = int(pari.eulerphi(m)) // 2
    return Lval(m, 1) * (1 if len(pari.factor(m)[0]) == 1 else 2) * (2 * m if m % 2 else m) / 2 ** d

def qbin(n, a, Q):                               # number of a-dimensional subspaces of F_Q^n
    num = den = 1
    for i in range(1, a + 1): num *= Q ** (n - a + i) - 1; den *= Q ** i - 1
    return num // den
def ubin(n, a, Q):                               # |U_n(Q)| / (|U_a(Q)| |U_{n-a}(Q)| Q^(a(n-a)))
    def U(r):
        x = 1
        for i in range(1, r + 1): x *= Q ** i - (-1) ** i
        return x
    return U(n) // (U(a) * U(n - a))

def p_patterns(m, n, p, k, par=0):
    """p not dividing m.  par: required parity of the sum of the a_P over the primes P of K inert over K^+ (Lemma D: 0 for
    m not a prime power; (n/2)(q-1)/2 for m = q prime and s = 0); if the primes split (no inert ones) and par = 1: no pattern.  Possible (a_P) for a Hermitian Z[zeta_m]-lattice of rank n with L^*/L = sum (O/P)^(a_P) of F_p-dimension k.
    Returns (f, npairs_or_ninert, selfconj, list of (pattern, local mass factor)); pattern = tuple of a over pairs {P, conj P}
    resp. over the inert primes of K^+."""
    f = order(p, m); g = int(pari.eulerphi(m)) // f
    selfconj = any(pow(p, e, m) == m - 1 for e in range(1, f + 1))
    res = []
    if selfconj:
        Q = p ** (f // 2)
        for pat in itertools.product(range(n + 1), repeat=g):
            if f * sum(pat) == k and sum(pat) % 2 == par % 2:
                lam = 1
                for a in pat: lam *= ubin(n, a, Q)
                res.append((pat, lam))
        return f, g, True, res
    for pat in itertools.product(range(n + 1), repeat=g // 2):
        if 2 * f * sum(pat) == k and par % 2 == 0:
            lam = 1
            for a in pat: lam *= qbin(n, a, p ** f)
            res.append((pat, lam))
    return f, g // 2, False, res

def l10(x): return math.log10(x.numerator) - math.log10(x.denominator) if isinstance(x, Fr) else math.log10(x)

NEBE_TABLE = {91: (53872, 13468, 4), 95: (107692, 53846, 2), 111: (480852, 240426, 2), 117: (132678, 66339, 2), 135: (75961, 75961, 1),
              148: (4827501, 4827501, 1), 152: (1666737, 1666737, 1), 216: (1714617, 1714617, 1), 228: (238203, 238203, 1),
              252: (71344, 17836, 4)}          # m: (h_K, |Cl(K)^2| = |Cl^+(K)| from the group structure, |U^+/N|), Nebe's table in Section 4

def mass_section(out, targets):
    P = out.append
    # checks: Nebe's L-values, relative class numbers, and two complete genera
    assert (Lval(21, 1), Lval(21, 2)) == (Fr(48, 63), Fr(16, 3)) and (Lval(28, 1), Lval(28, 2)) == (Fr(8, 7), Fr(416, 21))
    assert (Lval(25, 1), Lval(25, 2)) == (Fr(512, 25), Fr(5825408, 75))
    for m, (h, h2, u) in NEBE_TABLE.items(): assert hminus(m) == h, (m, hminus(m), h)
    assert std_mass(13, 2) == Fr(1, 312) + Fr(1, 676) and std_mass(7, 4) == Fr(1, 35280) + Fr(1, 57624)
    assert std_mass(5, 2) == Fr(1, 600) and std_mass(3, 4) == Fr(1, 155520)
    P("Checks of the mass routine (all exact, asserted in the script): the L-values in Nebe's Lemmas 2.4, 2.5 (conductors 21, 28, 25); "
      "h⁻(m) = h(ℚ(ζ_m)) for the ten fields of Nebe's table in §4; mass(ℤ[ζ₁₃], rank 2) = 1/312 + 1/676 (Leech, 13A, and N(A₁₂²)); "
      "mass(ℤ[ζ₇], rank 4) = 79/1728720 = 1/35280 + 1/57624 (Leech, 7A, and N(A₆⁴)); mass(ℤ[ζ₅], 2) = 1/600 and mass(ℤ[ζ₃], 4) = 1/155520 (E₈)."); P("")
    P("#### Hermitian genera over ℤ[ζ_q], q prime, for the surviving fixed-point-free types (n_1 = 0, q ≥ 7)"); P("")
    P("| target | type | primes of ℚ(ζ_q) over p | patterns (a_P) | standard mass | smallest local factor at p | log10 of the smallest mass |"); P("|---|---|---|---|---|---|---|")
    for t in targets:
        sv = survivors(t)
        for (q, nq, n1, s) in sorted(sv):
            if n1 or q < 7 or q == t.p: continue
            f, g, sc, pats = p_patterns(q, nq, t.p, t.k)
            sm = std_mass(q, nq); lam = min(l for _, l in pats)
            P("| %s | %d-(%d,0)-0 | f = %d, %s | %d | 10^%.1f | 10^%.1f | %.1f |" % (t.short, q, nq, f, "%d inert over ℚ(ζ_q)⁺" % g if sc else "%d conjugate pairs" % g,
                                                                               len(pats), l10(sm), math.log10(lam), l10(sm) + math.log10(lam)))
    P("")
    P("#### Rank 1 and rank 2 over ℤ[ζ_m], m composite (σ of order m with minimal polynomial Φ_m)"); P("")
    P("Necessary: every prime q | m has a surviving fixed-point-free type, and lcm(2, m) divides every theta coefficient (⟨−σ⟩ acts freely on L∖0)."); P("")
    P("| target | gcd of theta coefficients | m with φ(m) = 72 (ideal lattices) | m with φ(m) = 36 (rank 2) |"); P("|---|---|---|---|")
    cand = {}
    for t in targets:
        if t.A is None: continue
        g, fpf = theta_gcd_check(t)
        row = []
        for phi in (72, 36):
            ms = [m for m in range(3, 600) if m % 4 != 2 and int(pari.eulerphi(m)) == phi and len(pari.factor(m)[0]) > 1 and g % (m * (2 if m % 2 else 1)) == 0]
            cand[(t.short, phi)] = ms; row.append(", ".join(map(str, ms)) or "none")
        P("| %s | %d = %s | %s | %s |" % (t.short, g, str(pari.factor(g)).replace("Mat", ""), row[0], row[1]))
    P("")
    return cand

def ideal_section(out, t, ms):
    P = out.append
    P("#### Ideal lattices for the target %s" % t.short); P("")
    P("| m | 5 in ℚ(ζ_m) | ideals 𝔞 = αJJ̄𝔇 with 𝔞 = 𝔞̄ ∣ 5, N𝔞 = 5^%d | h(K), |Cl⁺(K)|, |U⁺/N| (Nebe) | lattices ≈ #𝔞·|Cl⁺|·|U⁺/N|/72 |" % t.k); P("|---|---|---|---|---|")
    tot = 0
    for m in ms:
        h, h2, u = NEBE_TABLE[m]
        if m % 5:
            f, g, sc, pats = p_patterns(m, 1, 5, t.k)
            na = len(pats); desc = "unramified, f = %d, %s" % (f, "%d inert primes of K⁺" % g if sc else "%d conjugate pairs 𝔭, 𝔭̄" % g)
            what = "%d: 𝔞 = product of %d pair(s) 𝔭𝔭̄;  L = 𝔮M, M even unimodular ideal lattice, 𝔮𝔮̄ = 𝔞" % (na, t.k // (2 * f)) if na else "none"
        else:
            m1 = m // 5; f = order(5, m1); g = int(pari.eulerphi(m1)) // f
            sc = any(pow(5, e, m1) == m1 - 1 for e in range(1, f + 1))
            # primes P_i (e = 4, residue degree f); a = a-bar; sum a_i f = k
            ok = (t.k % (f * g) == 0 and t.k // (f * g) <= 4 and (not sc or (t.k // (f * g)) % 2 == 0))
            na = 1 if ok else 0
            desc = "5 = (%s)⁴, f = %d" % ("𝔓" if g == 1 else "𝔓𝔓̄" if g == 2 else "%d primes" % g, f)
            what = "1: 𝔞 = (1−ζ₅)^%d;  L = (1−σ^%d)M, M even unimodular ideal lattice; L is 5-modular" % (t.k // (f * g), m1) if ok else "none"
        est = na * h2 * u / 72; tot += est
        P("| %d | %s | %s | %d, %d, %d | %s |" % (m, desc, what, h, h2, u, "%.0f" % est if na else "–"))
    P(""); P("Total ≈ %.0f lattices of rank 72." % tot); P("")

def rank2_section(out, t, ms):
    P = out.append
    P("#### Rank 2 over ℤ[ζ_m], φ(m) = 36, for the target %s" % t.short); P("")
    P("| m | 5 in ℚ(ζ_m) | standard mass | patterns (a_P): number, local factors | smallest mass | lattices ≥ mass·lcm(2,m) |"); P("|---|---|---|---|---|---|")
    for m in ms:
        f, g, sc, pats = p_patterns(m, 2, 5, t.k); sm = std_mass(m, 2)
        if not pats: P("| %d | f = %d | 10^%.1f | none | – | – |" % (m, f, l10(sm))); continue
        lam = sorted(set(l for _, l in pats))
        P("| %d | f = %d, %s | 10^%.2f | %d; factors %s | 10^%.1f | 10^%.1f |" % (m, f, "%d inert primes of K⁺ (norm 5^%d)" % (g, f // 2) if sc else "%d conjugate pairs (norm 5^%d)" % (g, f),
          l10(sm), len(pats), ", ".join("%d" % l if l < 10 ** 6 else "10^%.1f" % math.log10(l) for l in lam[:4]) + (" …" if len(lam) > 4 else ""),
          l10(sm) + math.log10(lam[0]), l10(sm) + math.log10(lam[0]) + math.log10(m * (2 if m % 2 else 1))))
    P("")

LEMMAS = r"""
## Setting and lemmas

L is an even lattice of rank n, p a prime with pL* ⊆ L, det L = p^k, min L ≥ m, min L* ≥ m'/p (p = 1: L unimodular).
σ ∈ Aut(L) has prime order q; F = L ∩ ker(σ − 1) (rank n_1), Z = L ∩ F^⊥ (rank (q − 1)n_q, a ℤ[ζ_q]-lattice of rank n_q),
π_F, π_Z the orthogonal projections, and [L : F ⊕ Z] = q^s.  Type: q-(n_q, n_1)-s.  K = ℚ(ζ_q), K⁺ its real subfield,
𝔓 = (1 − ζ_q), f = ord_q(p).  All statements below are proved; each was checked on the Leech lattice and on Γ72
(all known automorphism types survive; asserted in the script).

**Lemma A (glue and determinants).** (i) L/(F ⊕ Z) ≅ π_F(L)/F ≅ π_Z(L)/Z is elementary abelian of order q^s with trivial
σ-action, and s ≤ min(n_1, n_q).  (ii) π_F(L)* = L* ∩ ℚF and π_Z(L)* = L* ∩ ℚZ.  (iii) σ has the same type on L and on L*.
(iv) det F = q^s p^(k_F), det Z = q^s p^(k_Z) with k_F + k_Z = k, 0 ≤ k_F ≤ n_1, 0 ≤ k_Z ≤ (q − 1)n_q.

*Proof.* (i) q·x = (1 + σ + … + σ^(q−1))x + (q − 1 − σ − … − σ^(q−1))x ∈ F ⊕ Z, and (1 − σ)L ⊆ Z, so π_Z(L)/Z is killed
by 𝔓: it is a quotient of Z𝔓⁻¹/Z ≅ F_q^(n_q); and π_F(L)/F is a subgroup of q⁻¹F/F.  (ii) for x ∈ ℚF, (x, π_F(l)) = (x, l).
(iii) L* ∩ ℚF and L* ∩ ℚZ are the lattices F, Z of L*, of determinants q^(2s)/det F and q^(2s)/det Z by (ii); their product
is q^(4s)/(q^(2s) det L) = q^(2s') det L* with s' the invariant of L*, so s' = s.  (iv) F ⊆ L* ∩ ℚF ⊆ p⁻¹F (as pL* ⊆ L), so
the index p^(k_F) := [L* ∩ ℚF : F] satisfies 0 ≤ k_F ≤ n_1 and det F = p^(2k_F) det(L* ∩ ℚF) = p^(2k_F) q^(2s)/det F.
Same for Z; det F det Z = q^(2s) p^k. ∎

**Lemma H (Hermite).** With G ∈ {F, Z}, N = rank G: m ≤ γ_N (q^s p^(k_G))^(1/N) and m'/p ≤ γ_N (q^s p^(−k_G))^(1/N).

*Proof.* min G ≥ min L ≥ m; L* ∩ ℚG ⊆ L* has minimum ≥ m'/p and determinant q^(2s)/det G = q^s p^(−k_G) (Lemma A). ∎
Multiplying the two: m m'/p ≤ γ_N² q^(2s/N), so 72 ≤ γ_N² q^(2s/N) for the targets.  γ_N is bounded by the exact value
(N ≤ 8, N = 24), by the Cohn–Elkies table (9 ≤ N ≤ 36; printed values + 10⁻⁵) and by Levenshtein's bound (N > 36).

**Lemma B (parity).** (i) q odd, q ≠ p: s ≡ n_q (mod 2).  (ii) q = p odd: k_Z + s ≡ n_q (mod 2).  (iii) q = 2, p odd:
s ≡ n_1 ≡ n_q (mod 2).  (iv) p and q odd: n_1 is even.

*Proof.* The Hermitian dual of Z is Z^# = 𝔓^(q−2) Z* (the different of K is 𝔓^(q−2)).  Write the Jordan decomposition of
Z at 𝔓 as ⊥ Z_j with Z_j* = 𝔓^(−j) Z_j; then Z_j^# = 𝔓^(q−2−j) Z_j, and a 𝔓^i-modular Hermitian lattice with i odd has
even rank (π^(−i)h reduces to a non-degenerate alternating form, K/K⁺ being ramified at 𝔓 with odd residue characteristic).
So rank Z_j is even for j even, and v_q(det Z) = Σ j·rank Z_j ≡ Σ_(j odd) rank Z_j ≡ n_q (mod 2).  For q ≠ p,
v_q(det Z) = s; for q = p it is s + k_Z.  (iii), (iv): an even ℤ₂-lattice has a unimodular Jordan component of even rank. ∎

**Lemma C (the F_p[σ]-module L*/L), q ≠ p odd.** L*/L ≅ D_p(F) ⊕ D_p(Z) with σ trivial on D_p(F) ≅ F_p^(k_F), and
D_p(Z) ≅ ⊕_(𝔭 | p) (O_K/𝔭)^(a_𝔭) with 0 ≤ a_𝔭 ≤ n_q and a_𝔭̄ = a_𝔭.  Hence f | k_Z, and 2f | k_Z if f is odd.

*Proof.* L ⊗ ℤ_p = F_p ⊥ Z_p since q is a unit; D_p(Z) is a module over O_K/p = ⊕ O_K/𝔭 with at most n_q generators, and
the discriminant form pairs the 𝔭-part perfectly with the 𝔭̄-part.  The primes over p are permuted freely by complex
conjugation iff −1 ∉ ⟨p⟩ mod q iff f is odd. ∎

**Lemma D (norm residue symbol), q ≠ p odd, s = 0.** If f is even then k_Z/f = Σ a_𝔭 ≡ (n_q/2)(q − 1)/2 (mod 2).
In particular, for n_1 = 0 and n = 72 (and q ≠ p odd): 2·ord_q(p) divides k.

*Proof.* Let d ∈ K⁺ be the determinant of the Hermitian form h on ℚZ.  By reciprocity Π_v (d, K/K⁺)_v = 1.  d is totally
positive, so the symbols at infinity are 1; at a finite prime 𝔭⁺ ≠ 𝔓⁺ the symbol is 1 if 𝔭⁺ splits and (−1)^(v(d)) if it is
inert, and v_(𝔭⁺)(d) ≡ a_𝔭 for 𝔭 | p and ≡ 0 otherwise (Z is unimodular outside pq).  For s = 0 the lattice Z_q is
𝔓^(q−2)-modular in the Hermitian sense, i.e. of odd scale, hence an orthogonal sum of n_q/2 hyperbolic planes (Jacobowitz),
and d ∈ (−1)^(n_q/2) N(K_𝔓); −1 is a local norm iff q ≡ 1 (mod 4).  If f is odd all primes over p split in K/K⁺ and the
statement is Lemma C.  ∎
*Checks:* K₁₂ (p = 3, k = 6) with q = 7, n_q = 2 (f = 6, k/f = 1 ≡ 1·3); D₄ (p = 2, k = 2) with q = 3 (1 ≡ 1·1);
BW₁₆ (p = 2, k = 8) with q = 5 (2 ≡ 2·2) and q = 3 (4 ≡ 4·1); the 3-modular rank 24 lattices with q = 13 (f = 3, 6 | 12);
and, independently, on the targets themselves: the odd primes dividing every coefficient of θ_L and θ_(L*(5)) are exactly
the q allowed by B–D (table "Rank 1 and rank 2" below; asserted in the script).

**Lemma E.** q ≠ p, both odd (or p = 1): F is an even lattice with F*/F ≅ F_q^s ⊕ F_p^(k_F); the genus must exist
(n_1 even, det·(−1)^(n_1/2) ≡ 1 mod 4, oddity formula n_1 + Σ_r [a_r(r − 1) + 4·[ε_r = −]] ≡ 0 mod 8 with the signs tied to
the determinant; Conway–Sloane, Ch. 15, Thm 11).  Only the necessity of these conditions is used.

**Lemma T (theta series mod q).** For every j, #{v ∈ F : (v,v) = j} ≡ #{v ∈ L : (v,v) = j} (mod q), and the same for
(L* ∩ ℚF, L*).  *Proof:* σ permutes the vectors of norm j of L and its fixed points are those in F. ∎
T0: if n_1 = 0, every coefficient of θ_L and θ_(L*(p)) is divisible by q (and by lcm(2, m) if σ has order m and
characteristic polynomial a power of Φ_m, since then ⟨−σ⟩ acts freely on L∖{0}).
T1: for n_1 > 0 the number of vectors of norm ≤ R of F is at least 1 + Σ_(j ≤ R) r_j, r_j the least even non-negative
residue of the j-th coefficient, and at most (1 + 2√(R/m))^(n_1) (disjoint balls of radius √m/2); for n_1 ≤ 8 the number
of minimal vectors is at most the lattice kissing number.  T is applied where the theta series is unique (p = 1, p = 5).

**Not used / not proved here.** For q = 2, 3, 5 (and for 7-(10,12)-s) many types survive; Nebe's further tools (enumeration
of the genus of F, Lemma 2.3 on 3-elementary lattices, extremal bounds for modular lattices) were not applied, and an LP
bound for θ_F with the congruences of Lemma T was not attempted.  The lists for q ≤ 7 are therefore necessary conditions only.
"""

SUMMARY = r"""## Summary of the tables

* **No prime q ≥ 11 divides |Aut(L)|** for (34; 18, 20) and for the p = 7 target (28; 18, 28); for (32; 18, 20) only q = 13,
  for (36; 20, 20) only q = 19, in both cases acting fixed-point-freely (13-(6,0)-0, resp. 19-(4,0)-0).  In particular
  **no type with Hermitian rank n_q ≤ 2 survives**: 73-(1,0)-0 by parity (B); 37-(2,0)-0 by C (k = 32, 34: 36 ∤ k) and by the
  norm residue symbol D (k = 36: one inert prime with a = 1); 37-(1,36)-1, 41 ≤ q ≤ 71 with n_q = 1 by Hermite or B, C.
* q = 7: only 7-(10,12)-10 (and -8 for k = 36), and 7-(12,0)-0 for k = 36.  For the p = 5 targets, q = 5: 5-(n_5, 72 − 4n_5)-s with
  12 ≤ n_5 ≤ 16 and 5-(18,0)-0.  In type 5-(12,24)-12 the lattice L* ∩ ℚF has rank 24, determinant 1 and minimum ≥ 4, so it is the Leech
  lattice (equality in γ₂₄ = 4; Cohn–Kumar), and F is a sublattice of index 5^12 of it containing 5Λ₂₄ (F = √5·Λ₂₄ if k = 36).
  q = 3: 17 ≤ n_3 ≤ 28 for k = 32, 34 and n_3 ∈ {18, …, 26, 28} for k = 36, with large fixed lattice, and 3-(36,0)-0 for
  k = 32, 36 only.  q = 2: 27 ≤ n_2 ≤ 45 (28 ≤ n_2 ≤ 44 for k = 36), and σ = −1.
* All exclusions in the tables are proved (Lemmas A–E, H, T; Hermite constants from the literature).  Nothing was excluded
  heuristically.  The theta test T never decided a case on its own for the targets; it confirms C and D (gcd table below).
"""

SHORTLIST = r"""## Shortlist of enumerations

1. **Rank ≤ 2 over ℤ[ζ_q], q prime: nothing to enumerate** (no type survives; proved).
2. **Fixed-point-free types of prime order q ≥ 7** (13-(6,0)-0 for (32; 18, 20); 19-(4,0)-0 and 7-(12,0)-0 for (36; 20, 20)):
   the genus is fixed by the pattern (a_𝔭) of Lemma C; masses ≥ 10^46.  Infeasible.  The standard masses are exact
   (rational L-values); the local factor 1 at the ramified prime is verified by complete genera for n_q = 2 (q = 13) and
   n_q = 4 (q = 7) and is the Gan–Hanke–Yu value for the parahoric with reductive quotient Sp_n; for n_q ≥ 6 it is not
   checked independently here.  Local factors at p: Gaussian binomials (split pair) resp. their unitary analogues (inert).
3. **Rank 2 over ℤ[ζ_m], φ(m) = 36** (only for (36; 20, 20); m = 57, 63, 76, 108): masses ≥ 10^8.4, i.e. ≥ 10^10 lattices
   of rank 72.  Infeasible on 4 cores.
4. **Ideal lattices (rank 1 over ℤ[ζ_m], φ(m) = 72): only for (36; 20, 20), m ∈ {95, 135, 152, 216, 228, 252}**; the
   targets (34; 18, 20), (32; 18, 20) and p = 7 (28; 18, 28) are not ideal lattices over any cyclotomic field (proved:
   gcd of the theta coefficients, resp. Lemma C for p = 7).  With (J, α) an ideal lattice, L*/L ≅ O/𝔞, 𝔞 = αJJ̄𝔇:
   * m = 95, 135 (5 ramified): 𝔞 = (1 − ζ₅)² is forced, L = (1 − σ^(m/5))M ≅ (J, b_(α₀β)) with M = (J, b_(α₀)) an even
     unimodular ideal lattice and β = 2 − ζ₅ − ζ₅⁻¹; such L is automatically 5-modular (L*(5) = (J, b_(α₀βε^(±2))), ε a unit
     of ℚ(√5)), so a hit would be an extremal 5-modular lattice of rank 72.  About 1500 and 1050 lattices.
   * m = 152, 216, 228 (5 unramified, two conjugate pairs of primes of norm 5^18): L = 𝔭M, M even unimodular ideal lattice.
     About 46000, 48000, 6600 lattices.  m = 252 (six pairs of norm 5^6): L = 𝔭₁𝔭₂𝔭₃M, 20 choices of 𝔞; about 20000 lattices.
   These are exactly the six of Nebe's ten fields (§4 of her paper) with lcm(2, m) dividing the gcd 143640 of the theta
   coefficients; her unimodular ideal lattices M are the input.  In total about 1.2·10^5 lattices of rank 72 and determinant
   5^36 (Gaussian heuristic: minimum about 10), each to be killed by one vector of norm < 20: feasible as lattice reduction.
   The bottleneck is the explicit class group of a field of degree 72 (Nebe used Magma; PARI's bnfinit was not tried here).
   The counts are estimates (#𝔞·|Cl⁺|·|U⁺/N|/72 with Nebe's class group data); the lists of fields and of 𝔞 are proved.
   Order of attack: 135 and 95 first (smallest, and 5-modular), then 228, 252, 152, 216.
"""

def report72(path):
    """n = 72: exactly the output of scripts/aut_types72.py"""
    D_ODD[0] = False
    out = []
    P = out.append
    P("# Types of automorphisms of prime order of the rank-72 prime-level targets"); P("")
    P("Generated entirely by `scripts/aut_types72.py` (a few seconds); do not edit by hand.  Method: G. Nebe, *Automorphisms of extremal "
      "unimodular lattices in dimension 72* (arXiv:1409.8473), §3, adapted to p-elementary lattices.  Targets: results/theta_targets72.md.")
    out.append(LEMMAS)
    P("## Checks of the tests on known lattices"); P("")
    self_checks(out)
    P("## Targets"); P("")
    targets = []
    for (k, m, mp) in ((34, 18, 20), (32, 18, 20), (36, 20, 20)):
        A, B = target_thetas(5, k, m, mp)
        t = Target("p = 5, det 5^%d, min L = %d, min L*(5) = %d  (kissing numbers %d, %d)" % (k, m, mp, A[m // 2], B[mp // 2]), 72, 5, k, m, mp, A, B)
        t.short = "(%d; %d, %d)" % (k, m, mp); targets.append(t)
        table(t, out)
    t7 = Target("p = 7, det 7^28, min L = 18, min L*(7) = 28", 72, 7, 28, 18, 28); t7.short = "p = 7 (28; 18, 28)"
    table(t7, out)
    assert all(x[1] in (8, 24) for x in TIES)
    P("Hermite tests are floating-point comparisons of logarithms.  Smallest margin of a failed inequality in any table: %.1e (rank 42, "
      "Levenshtein; the next ones, 7e-6, are in rank 25, where the 1e-5 added to the Cohn–Elkies value changes log γ by 5e-7).  %d comparisons "
      "are equalities up to rounding; all of them are in rank 8 or 24, where γ is exact (equality: E₈, Leech), and they are treated as allowed."
      % (MARGIN[0], len(TIES))); P("")
    # the statements of the summary, asserted
    big = {t.short: sorted(key for key in survivors(t) if key[0] >= 11) for t in targets + [t7]}
    assert big == {"(34; 18, 20)": [], "(32; 18, 20)": [(13, 6, 0, 0)], "(36; 20, 20)": [(19, 4, 0, 0)], "p = 7 (28; 18, 28)": []}, big
    seven = {t.short: sorted(key for key in survivors(t) if key[0] == 7) for t in targets}
    assert seven == {"(34; 18, 20)": [(7, 10, 12, 10)], "(32; 18, 20)": [(7, 10, 12, 10)], "(36; 20, 20)": [(7, 10, 12, 8), (7, 10, 12, 10), (7, 12, 0, 0)]}
    assert not p_patterns(216, 1, 7, 28)[3] and 28 % (order(7, 36) * 2) != 0
    P(SUMMARY)
    P("## Hermitian genera and masses"); P("")
    cand = mass_section(out, targets + [t7])
    t36 = targets[2]
    ideal_section(out, t36, cand[(t36.short, 72)])
    rank2_section(out, t36, cand[(t36.short, 36)])
    P("p = 7, (28; 18, 28): fixed-point-free types survive only for q = 2, 3, 7.  The fields with φ(m) = 72 and m | 2^a 3^b 7^c are "
      "ℚ(ζ216) (7 has f = 18, two conjugate pairs: k ∈ {0, 36, 72}) and ℚ(ζ252) (7 = (𝔓𝔓̄)^6, f = 6: 12 | k): k = 28 is impossible, "
      "so this target is not an ideal lattice either.")
    P("")
    P(SHORTLIST)
    text = "\n".join(out)
    with open(path, "w") as fh: fh.write(text + "\n")
    return text

# ======================================================================================================== n = 92

def eis_genus_check():
    """Independent check of std_mass and of the local factors at an inert prime p and of Lemma D for odd f:
    Hermitian Z[zeta_3]-lattices of rank 2 with s = 0 and L^#/L = O/(p) (p inert) resp. O/P + O/conj(P) (p split) are the even
    quaternary lattices of determinant p^2 with pL* < L and a fixed-point-free automorphism of order 3.  The genus of
    these real lattices is enumerated (Minkowski-reduced Gram matrices, prod g_ii <= 4 det), and
    sum_L #{sigma in Aut L: sigma^3 = 1, sigma fixed-point-free} / |Aut L| is compared with the prediction."""
    def forms(det):
        out = []
        for a in range(2, 40, 2):
            for b in range(a, 40, 2):
                if a * b > 4 * det: break
                for c in range(b, 40, 2):
                    if a * b * c > 4 * det: break
                    for d in range(c, 40, 2):
                        if a * b * c * d > 4 * det: break
                        for x12, x13, x14 in itertools.product(range(-(a // 2), a // 2 + 1), repeat=3):
                            for x23, x24 in itertools.product(range(-(b // 2), b // 2 + 1), repeat=2):
                                for x34 in range(-(c // 2), c // 2 + 1):
                                    M = pari.matrix(4, 4, [a, x12, x13, x14, x12, b, x23, x24, x13, x23, c, x34, x14, x24, x34, d])
                                    if pari.matdet(M) == det: out.append(M)
        return out
    def classes(det, p):
        reps = []
        for M in forms(det):
            if not all(pari.matdet(pari.matrix(i, i, [M[r][c] for r in range(i) for c in range(i)])) > 0 for i in range(1, 5)): continue
            Mi = p * M ** -1
            if any(pari.denominator(Mi[r][c]) != 1 for r in range(4) for c in range(4)): continue
            if any(pari.qfisom(M, R) != 0 for R in reps): continue
            reps.append(M)
        return reps
    def fpf3(M):
        gens = pari.qfauto(M)[1]; I = pari.matid(4); G = {str(I): I}; fr_ = [I]
        while fr_:
            new = []
            for g in fr_:
                for h in gens:
                    x = g * h
                    if str(x) not in G: G[str(x)] = x; new.append(x)
            fr_ = new
        return sum(1 for g in G.values() if g ** 3 == I and g != I and pari.matdet(g - I) != 0), len(G)
    rows = []
    for p in (2, 5, 7, 11):
        f, g, sc, pats = p_patterns(3, 2, p, 2, par=1)
        pred = sum((std_mass(3, 2) * lam for _, lam in pats), Fr(0))
        reps = classes(p * p, p); tot = Fr(0)
        for M in reps:
            a, o = fpf3(M); tot += Fr(a, o)
        assert tot == pred, (p, tot, pred)
        rows.append((p, "inert" if sc else "split", len(reps), tot))
    return rows

def compact_types(sv, qs):
    """'q-(nq,n1)-s1,s2; ...' for the surviving types with q in qs"""
    by = {}
    for (q, nq, n1, s) in sorted(sv):
        if q in qs: by.setdefault((q, nq, n1), []).append(s)
    return "; ".join("%d-(%d,%d)-%s" % (q, nq, n1, ",".join(map(str, ss))) for (q, nq, n1), ss in sorted(by.items()))

def nq_ranges(sv, q):
    return fmt_list(sorted(set(nq for (qq, nq, n1, s) in sv if qq == q)))

def table92(t, out):
    """as table(), but q = 2, 3 summarised by the surviving n_q"""
    P = out.append
    P("### %s" % t.name); P("")
    P("n = %d, p = %d, k = %d, min L ≥ %d, min L* ≥ %s; %s." % (t.n, t.p, t.k, t.m, t.mdual,
      "unique theta series (tests T0, T1)" if t.A is not None else "%d free parameters (test T0 on the integral family; T1 not applied)" % t.fam["free"])); P("")
    P("| q | ord_q(p) | surviving types q-(n_q, n_1)-s [possible k_F] | excluded n_q: test that excludes every (s, k_F) |"); P("|---|---|---|---|")
    for q in primes_for(t.n):
        an = analyse(t, q)
        f = order(t.p, q) if q != t.p else "–"
        surv, exc = [], {}
        for (nq, n1), d in sorted(an.items()):
            if d["ok"]: surv.append((nq, n1, d["ok"]))
            else: exc.setdefault(d["why"], []).append(nq)
        if q in (2, 3) and surv:
            cell = "n_q ∈ {%s} (%d types (n_q, s); s, k_F not listed)%s" % (fmt_list([x[0] for x in surv if x[1] > 0]), sum(len(x[2]) for x in surv if x[1] > 0),
                    "; and %d-(%d,0)-0" % (q, t.n // (q - 1)) if any(x[1] == 0 for x in surv) else "")
        else:
            cell = "<br>".join("; ".join("%d-(%d,%d)-%d [%s]" % (q, nq, n1, s, fmt_list(kFs)) for s, kFs in sorted(ok.items())) for nq, n1, ok in surv)
        P("| %d | %s | %s | %s |" % (q, f, cell or "**none**", "<br>".join("%s: %s" % (fmt_list(v), key) for key, v in sorted(exc.items(), key=lambda kv: kv[1])) or "–"))
    P("")

def why_class(w):
    if w is None: return "survives"
    if w.startswith("Hermite"): return "Hermite"
    if w.startswith("theta"): return "theta T0" if "T0" in w else "theta T1"
    return w

LEMMAS92 = r"""
## Setting and lemmas

L is an even lattice of rank n = 92, p a prime with pL* ⊆ L, det L = p^k, min L ≥ m, min L* ≥ m'/p.
σ ∈ Aut(L) has prime order q; F = L ∩ ker(σ − 1) (rank n_1), Z = L ∩ F^⊥ (rank (q − 1)n_q, a ℤ[ζ_q]-lattice of rank n_q),
and [L : F ⊕ Z] = q^s.  Type: q-(n_q, n_1)-s.  K = ℚ(ζ_q), K⁺ its real subfield, 𝔓 = (1 − ζ_q), f = ord_q(p).
Lemmas A, B, C, E, H and T(T1) are those of results/aut_types72.md (proofs there; nothing in them depends on n), with
m m'/p ≥ n = 92 in the remark after Lemma H.  Changes and additions for rank 92:

**Lemma 0 (duality).** Aut(L) = Aut(L*(p)), and σ has the same type on L and L* (Lemma A(iii)).  The target list of
results/theta_targets_map.json has k ≤ n/2 only; the target (n − k; m', m) is the rescaled dual of (k; m, m') and has the
same automorphism types.  Nothing is lost by treating k ≤ 46.

**Lemma D (norm residue symbol), q ≠ p odd, s = 0 — now also for odd f.**  Σ_(𝔭 | p, 𝔭 = 𝔭̄) a_𝔭 ≡ (n_q/2)(q − 1)/2 (mod 2).
If f is even, every 𝔭 | p is fixed by complex conjugation and the left side is k_Z/f (as before).  **If f is odd, no 𝔭 is
fixed (all primes over p split in K/K⁺), the left side is 0, and the condition reads: (n_q/2)(q − 1)/2 is even.**

*Proof.* As in results/aut_types72.md: d = det h ∈ K⁺ is totally positive; by reciprocity Π_v (d, K/K⁺)_v = 1; the
symbols are 1 at infinity and at split primes, (−1)^(v(d)) at inert unramified primes (v(d) ≡ a_𝔭 at 𝔭 | p, ≡ 0 at
primes not dividing pq), and at 𝔓⁺ the symbol is (−1, K_𝔓/K⁺_𝔓) = (−1)^((q−1)/2) raised to n_q/2, because for s = 0
the lattice Z_q is an orthogonal sum of n_q/2 hyperbolic planes, so d ∈ (−1)^(n_q/2) N(K_𝔓^×).  The argument nowhere
uses that f is even; the rank-72 script imposed the condition only for even f (a valid but weaker test).  ∎
*Checks:* (i) Leech and Γ72 (p = 1, where the rank-72 script already applied the full condition).  (ii) Independent
enumeration (asserted in the script): the Hermitian ℤ[ζ₃]-lattices of rank 2 with s = 0 and L^#/L ≅ O/(p) are the even
quaternary lattices of determinant p² with pL* ⊆ L and a fixed-point-free automorphism of order 3.  For p = 7 (split,
f = 1, (n_q/2)(q − 1)/2 = 1 odd) the genus of these real lattices has one class, [[2,1],[1,4]]², whose automorphism group
(order 32) has no element of order 3: the type is indeed impossible.  For p = 2, 5, 11 (inert) the mass found equals the
prediction (table in "Checks").
Its effect at n = 72 is listed under "Remark on rank 72" in the checks.

**Lemma T0 for non-unique theta series.**  Let 𝓕 = {a₀ + G t : t ∈ ℤ^r'} be the set of all pairs (θ_L, θ_(L*(p))) (coefficients
of q^j, j < T, both series) in the space of results/theta_targets_map.json with the prescribed leading terms and with even
integral coefficients for j ≥ 1 (an affine lattice, computed exactly; positivity is ignored).  If σ of prime order q acts
fixed-point-freely, then σ also acts fixed-point-freely on L*, so some member of 𝓕 has all coefficients (j ≥ 1, both series)
divisible by q; if σ has order m and characteristic polynomial a power of Φ_m, ⟨−σ⟩ acts freely on L∖{0} and on L*∖{0},
so some member is ≡ 0 mod lcm(2, m).  Decided exactly by matsolvemod.  *Proof:* Lemma T. ∎  For a unique theta series this
is the gcd test of the rank-72 script (asserted to agree).  T1 needs the residues of individual coefficients and is applied
only to the 15 targets with a unique theta series.

**Lemma P (patterns for ℤ[ζ_m], p ∤ m).**  For a Hermitian ℤ[ζ_m]-lattice with L^#/L ≅ ⊕ (O/𝔭)^(a_𝔭), a_𝔭 = a_𝔭̄ (Lemma C),
Lemma D holds with right-hand side 0 when m is not a prime power (then K/K⁺ is unramified at every finite prime), and with
(n_q/2)(q − 1)/2 when m = q is prime and s = 0.  These are the patterns counted in the mass tables.

**Not used / not proved here.**  For q ≤ 13 and for 23-(4,4)-4 many types survive; Nebe's further tools (enumeration of the
genus of F, extremal bounds for modular lattices, an LP for θ_F) were not applied.  The lists are necessary conditions only.
"""

def report92():
    D_ODD[0] = True
    out = []; P = out.append
    P("# Types of automorphisms of prime order of the rank-92 prime-level targets"); P("")
    P("Generated entirely by `python3 scripts/aut_types.py 92` (about four minutes, one process); do not edit by hand.  Method: G. Nebe, "
      "*Automorphisms of extremal unimodular lattices in dimension 72* (arXiv:1409.8473), §3, adapted to p-elementary lattices, as in "
      "results/aut_types72.md.  Targets: results/theta_targets_map.json, rank 92 (PLAN 8.32).  **All exclusions are proofs** (Hermite "
      "constants from the literature: exact values, Cohn–Elkies table, Levenshtein's bound); nothing is excluded heuristically.  "
      "Estimates of numbers of lattices from masses are marked as such.")
    out.append(LEMMAS92)
    # ---------------------------------------------------------------- checks
    P("## Checks"); P("")
    junk = []
    self_checks(junk)                                  # Leech, Gamma72: all known types survive (asserted), now with Lemma D for odd f
    P("* Lemmas on known lattices (asserted; Lemma D for odd f switched on):"); P("")
    for line in junk[:3]: P("  " + line)
    P("")
    rows = eis_genus_check()
    P("* Masses (asserted): std_mass(ℤ[ζ₃], rank 2) × local factor at p, against the enumerated genus of even quaternary lattices of "
      "determinant p² with pL* ⊆ L, counting fixed-point-free automorphisms of order 3: " +
      "; ".join("p = %d (%s): %d class(es), mass %s" % r for r in rows) + ".  (The split case p = 7 is excluded by Lemma D for odd f, "
      "and indeed no such lattice exists.)  Also re-asserted: h⁻(47) = 695 = h(ℚ(ζ₄₇)), Nebe's L-values "
      "for conductor 21, and the complete genera mass(ℤ[ζ₁₃], 2) = 1/312 + 1/676 and mass(ℤ[ζ₇], 4) = 1/35280 + 1/57624 of the rank-72 script.")
    assert hminus(47) == 695
    assert (Lval(21, 1), Lval(21, 2)) == (Fr(48, 63), Fr(16, 3)) and std_mass(13, 2) == Fr(1, 312) + Fr(1, 676) and std_mass(7, 4) == Fr(1, 35280) + Fr(1, 57624)
    P("")
    # rank 72 with the strengthened Lemma D
    D_ODD[0] = False
    t72 = []
    for (k, m, mp) in ((34, 18, 20), (32, 18, 20), (36, 20, 20)):
        A_, B_ = target_thetas(5, k, m, mp); t72.append(Target("", 72, 5, k, m, mp, A_, B_))
    t72.append(Target("", 72, 7, 28, 18, 28))
    before = [survivors(t) for t in t72]
    D_ODD[0] = True
    after = [survivors(t) for t in t72]
    diff72 = [sorted(set(b) - set(a)) for a, b in zip(after, before)]
    if not any(diff72):
        P("* Remark on rank 72: with Lemma D for odd f switched on, the lists of surviving types of the four rank-72 targets "
          "(three at p = 5, one at p = 7) are unchanged (asserted), so results/aut_types72.md stays valid as published.")
    else:
        P("* Remark on rank 72: with Lemma D for odd f the four rank-72 targets lose the types %s (listed as surviving in "
          "results/aut_types72.md)." % "; ".join("%s: %s" % (nm, ", ".join("%d-(%d,%d)-%d" % x for x in dd) or "none") for nm, dd in
                 zip(["(34; 18, 20)", "(32; 18, 20)", "(36; 20, 20)", "p = 7 (28; 18, 28)"], diff72)))
    P("")
    # ---------------------------------------------------------------- the targets
    MARGIN[0] = 9.0; del TIES[:]
    d = json.load(open(MAP_JSON))
    targets = []
    for p in (2, 3, 5, 7, 11, 13):
        lev = d["levels"]["92,%d" % p]
        assert lev["spaces"] and all(v["full"] for v in lev["spaces"].values())
        for rec in lev["targets"]:
            k, m, mp = rec["k"], rec["m"], rec["mp"]
            fam = target_family(p, 92, k, m, mp); T = fam["T"]
            assert fam["free"] == rec["free"] and T == lev["T"]
            if fam["A"] is not None:
                assert [fam["A"][m // 2]] * 2 == rec["kiss"] and [fam["B"][mp // 2]] * 2 == rec["kiss_dual"]
            else:
                assert [list(fam_row(fam, m // 2)), list(fam_row(fam, T + mp // 2))] == rec["cong"]
            t = Target("(p; k; m, m') = (%d; %d; %d, %d)" % (p, k, m, mp), 92, p, k, m, mp, fam["A"], fam["B"])
            t.fam = fam; t.rec = rec; t.short = "(%d; %d; %d, %d)" % (p, k, m, mp)
            t.sv = survivors(t)
            targets.append(t)
    assert len(targets) == d["per_rank"]["92"]["n_targets_all_levels"] == 865
    # unique series: family T0 == gcd test
    for t in targets:
        if t.A is not None:
            g = 0
            for x in t.A[1:] + t.B[1:]: g = math.gcd(g, x)
            t.gcd = g
            assert all(fam_solvable(t.fam, q) == (g % q == 0) for q in primes_for(92) if q > 2)
    P("* Theta families: for all %d targets the number of free parameters, the kissing numbers (unique series) and the congruence "
      "classes of the kissing numbers (families) recomputed here agree with results/theta_targets_map.json (asserted); for the 15 "
      "unique series the family test T0 agrees with the gcd test for every odd q ≤ 89 (asserted)." % len(targets))
    P("")
    tie_ranks = sorted(set(x[1] for x in TIES))
    P("* Hermite tests are floating-point comparisons of logarithms; smallest margin of a failed inequality over all %d targets: %.1e "
      "(far above the rounding error, about 1e-13, of the computed bounds); %d distinct comparisons are equalities up to rounding "
      "(ranks %s, where γ is known exactly), treated as allowed (which can only enlarge the lists)."
      % (len(targets), MARGIN[0], len(set(TIES)), ", ".join(map(str, tie_ranks)) or "–"))
    P("")
    # ---------------------------------------------------------------- 1. target list
    P("## 1. The rank-92 targets"); P("")
    nper = {p: sum(1 for t in targets if t.p == p) for p in (2, 3, 5, 7, 11, 13)}
    P("p = 2, 3: no target (proved in results/theta_targets_map.md).  p = 5: %d, p = 7: %d, p = 11: %d, p = 13: %d targets with k ≤ 46 "
      "(the rescaled duals (92 − k; m', m) are not listed separately, Lemma 0); levels 17, 19, 23 were not reached by the theta map.  "
      "γ(L) = m/p^(k/92), γ(L*) = (m'/p)·p^(k/92); required Hermite invariant max(γ(L), γ(L*)) ≥ √92 = 9.5917; best known γ in rank 92: "
      "8.9057 (Mordell–Weil, Shioda j = 0, p = 47)." % (nper[5], nper[7], nper[11], nper[13])); P("")
    P("Columns 'q = 5', 'q = 7': the n_q of the surviving types; 'q ≥ 11': all surviving types q-(n_q, n_1)-s; 'fpf': the odd primes q with a "
      "surviving fixed-point-free type (q − 1 | 92 forces q ∈ {3, 5, 47}).  q = 2 and 3 survive with fixed points for every target "
      "(full tables in §3).  Kissing numbers: exact LP ranges intersected with the congruence class (unique value if free = 0)."); P("")
    P("| p | k | m | m' | free | γ(L) | γ(L*) | kiss(L) | kiss(L*) | q = 5: n_q | q = 7: n_q | q ≥ 11: surviving types | fpf |")
    P("|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for t in targets:
        r = t.rec
        fk = lambda x: ("%d" % x[0] if x[0] == x[1] else "%s..%s" % (x[0], x[1])) if x else "?"
        fpf = sorted(set(q for (q, nq, n1, s) in t.sv if n1 == 0 and q > 2))
        P("| %d | %d | %d | %d | %d | %.4f | %.4f | %s | %s | %s | %s | %s | %s |" % (t.p, t.k, t.m, t.mp, r["free"], r["gamma"], r["gamma_dual"],
          fk(r["kiss"]), fk(r["kiss_dual"]), nq_ranges(t.sv, 5) or "–", nq_ranges(t.sv, 7) or "–",
          compact_types(t.sv, [q for q in primes_for(92) if q >= 11]) or "–", ", ".join(map(str, fpf)) or "–"))
    P("")
    # ---------------------------------------------------------------- 2. unique theta series
    P("## 2. The 15 targets with a unique theta series (all at p = 5)"); P("")
    P("a_j = number of vectors of norm 2j in L, b_j = in L' = L*(5) (norm 2j in L' is norm 2j/5 in L*).  gcd over all j ≥ 1 < T = 100 "
      "of a_j, resp. b_j, resp. both.  Odd q ≤ 89 allowed by T0 = odd prime divisors of the joint gcd."); P("")
    P("| (k; m, m') | a_(m/2), a_(m/2+1), a_(m/2+2) | b_(m'/2), b_(m'/2+1), b_(m'/2+2) | gcd(a) | gcd(b) | gcd(both) | 94 ∣ gcd? | 282 ∣ gcd? |")
    P("|---|---|---|---|---|---|---|---|")
    uniq = [t for t in targets if t.A is not None]
    assert len(uniq) == 15 and all(t.p == 5 for t in uniq)
    for t in uniq:
        ga = 0
        for x in t.A[1:]: ga = math.gcd(ga, x)
        gb = 0
        for x in t.B[1:]: gb = math.gcd(gb, x)
        fac = lambda g: str(pari.factor(g)).replace("Mat", "")
        P("| (%d; %d, %d) | %s | %s | %d = %s | %d = %s | %d = %s | %s | %s |" % (t.k, t.m, t.mp, ", ".join(str(x) for x in t.A[t.m // 2:t.m // 2 + 3]),
          ", ".join(str(x) for x in t.B[t.mp // 2:t.mp // 2 + 3]), ga, fac(ga), gb, fac(gb), t.gcd, fac(t.gcd),
          "yes" if t.gcd % 94 == 0 else "no", "yes" if t.gcd % 282 == 0 else "no"))
    P("")
    # ---------------------------------------------------------------- 3. tables
    P("## 3. Full tables for a shortlist of targets"); P("")
    P("The cheapest target of each level, the 15 unique theta series, and one target with k = 46 per level (q = 47).  For q = 2, 3 only the "
      "surviving n_q are listed."); P("")
    def best(p): return min((t for t in targets if t.p == p), key=lambda t: max(t.rec["gamma"], t.rec["gamma_dual"]))
    short = []
    for p in (7, 11, 13, 5): short.append(best(p))
    short += uniq
    for key in ((7, 46, 26, 26), (11, 46, 32, 32), (13, 46, 40, 40)):
        short.append(next(t for t in targets if (t.p, t.k, t.m, t.mp) == key))
    seen = set()
    for t in short:
        if t.short in seen: continue
        seen.add(t.short); table92(t, out)
    # ---------------------------------------------------------------- 4. large primes, q = 47, q = 23
    P("## 4. Large primes; q = 47 and q = 23"); P("")
    P("For each prime q ≥ 11 and each n_q: how many of the %d targets admit the type, and the tests that exclude it for the others "
      "(a type is excluded for a target when every (s, k_F) fails; the first failing test group is counted)." % len(targets)); P("")
    P("| q | n_q | n_1 | targets admitting a type (s) | (p, k) of these targets | excluded by (number of targets) |"); P("|---|---|---|---|---|---|")
    big = {}; bigwhy = {}
    for q in [q for q in primes_for(92) if q >= 11]:
        ans = [analyse(t, q) for t in targets]
        for nq in range(1, 92 // (q - 1) + 1):
            n1 = 92 - (q - 1) * nq; adm = []; why = {}
            for t, an in zip(targets, ans):
                dd = an[(nq, n1)]
                if dd["ok"]: adm.append((t, sorted(dd["ok"])))
                else:
                    w = why_class(dd["why"]); why[w] = why.get(w, 0) + 1
            big[(q, nq)] = adm; bigwhy[(q, nq)] = why
            pk = {}
            for t, ss in adm: pk[(t.p, t.k)] = pk.get((t.p, t.k), 0) + 1
            P("| %d | %d | %d | %s | %s | %s |" % (q, nq, n1, "%d (s ∈ {%s})" % (len(adm), ",".join(map(str, sorted(set(x for _, ss in adm for x in ss))))) if adm else "**0**",
              ", ".join("(%d, %d)×%d" % (a, b, c) for (a, b), c in sorted(pk.items())) or "–", ", ".join("%s: %d" % kv for kv in sorted(why.items())) or "–"))
    P("")
    adm47 = big[(47, 2)]; adm23 = big[(23, 4)]
    assert all(t.k == 46 and t.p in (5, 11, 13) for t, _ in adm47)
    assert sorted(t.short for t, _ in adm47) == sorted(t.short for t in targets if t.k == 46 and t.p != 7)
    assert not big[(47, 1)] and not big[(23, 1)] and not big[(23, 2)] and not big[(23, 3)]
    assert all(set(bigwhy[key]) == {"Hermite"} for key in ((47, 1), (23, 1), (23, 2), (23, 3)))
    big11 = sorted(set(q for (q, nq), adm in big.items() if adm))
    P("**q = 47 (Hermitian rank 2 over ℤ[ζ₄₇]; SL₂(47)/PSL₂(47)).**  47-(1,46)-s is impossible for every target (Hermite on F and on "
      "L* ∩ ℚF of rank 46: m m'/p ≤ γ₄₆² 47^(2s/46) < 92).  **47-(2,0)-0 survives exactly for the %d targets with k = 46 and p ∈ {5, 11, 13}** "
      "(2 at p = 5, 24 at p = 11, 21 at p = 13): Lemma C (f = 46: k = 46a) and Lemma D (a ≡ (2/2)·23 ≡ 1) force k = 46, and T0 (some "
      "integral theta series ≡ 0 mod 47) holds for all of them.  For p = 7 (f = 23, one conjugate pair, k = 46 possible by C) the type "
      "is excluded by Lemma D for odd f ((n_q/2)(q − 1)/2 = 23 odd) and, independently, by T0 for all six k = 46 targets.  So a target "
      "with an element of order 47 is a Hermitian ℤ[ζ₄₇]-lattice of rank 2 of determinant p^46 with L^#/L ≅ O/pO ≅ F_(p^46) "
      "(p = 5, 11, 13 inert in ℚ(ζ₄₇)), unimodular at 47; its genus is unique (§5)." % len(adm47)); P("")
    P("**q = 23.**  Only 23-(4,4)-4 survives (n_q = 1, 2, 3 are excluded by Hermite for every target), for %d targets: %s.  In this type "
      "s = n_1, so π_F(L) = 23⁻¹F ⊆ F*; hence F ≅ N(23) (norms multiplied by 23) with N an even lattice of rank 4 and determinant "
      "p^(k_F), and L* ∩ ℚF = 23F* ≅ N*(23).  The Hermite conditions on F reduce to min N ≥ m/23 (automatic, N even, m ≤ 46) and "
      "min N* ≥ m'/(23p), which do not exclude it; Z is a ℤ[ζ₂₃]-lattice of rank 4 (not of rank ≤ 2).  T1 is applied for the unique series "
      "(k = 45, 46 at p = 5) and does not exclude it." % (len(adm23), ", ".join("(%d, %d)×%d" % (a, b, c) for (a, b), c in
      sorted({(t.p, t.k): sum(1 for u, _ in adm23 if (u.p, u.k) == (t.p, t.k)) for t, _ in adm23}.items())))); P("")
    P("**Primes q ≥ 11 that survive for some target:** %s.  **Fixed-point-free elements of prime order q > 5 survive only for q = 47**, "
      "and only for the %d targets of the previous paragraph (q − 1 | 92 restricts fixed-point-free primes to 3, 5, 47).  No prime "
      "q ≥ 29 other than 47 is possible for any target." % (", ".join(map(str, big11)), len(adm47))); P("")
    assert set(big11) <= {11, 13, 23, 47}
    # ---------------------------------------------------------------- 5. composite m, masses
    P("## 5. Hermitian structures of rank ≤ 2: element orders m with φ(m) = 92 or 46, genera and masses"); P("")
    ms = [m for m in range(3, 2000) if int(pari.eulerphi(m)) in (46, 92)]
    assert ms == [47, 94, 141, 188, 282]
    P("φ(m) = 46: m = 47, 94 (rank 2 over ℚ(ζ₄₇)); φ(m) = 92: m = 141, 188, 282 (ideal lattices over ℚ(ζ₁₄₁) = ℚ(ζ₂₈₂) and ℚ(ζ₁₈₈)).  "
      "Necessary: every odd prime q | m has a surviving fixed-point-free type, and some integral theta series of the target is ≡ 0 mod "
      "lcm(2, m) (Lemma T0); then the pattern condition (Lemmas C, P) on L^#/L ≅ ⊕ (O/𝔭)^(a_𝔭) of order p^k."); P("")
    P("| m | φ(m) | rank | T0 mod lcm(2, m): targets passing | + fixed-point-free types for all odd q ∣ m | patterns (a_𝔭) for these targets | survivors |")
    P("|---|---|---|---|---|---|---|")
    surv_m = {}
    for m in ms:
        rk = 92 // int(pari.eulerphi(m)); M = m * (2 if m % 2 else 1)
        passT = [t for t in targets if fam_solvable(t.fam, M)]
        oddq = [q for q in (3, 5, 47) if m % q == 0]
        passF = [t for t in passT if all(any(x[0] == q and x[2] == 0 for x in t.sv) for q in oddq)]
        mfield = m // 2 if m % 4 == 2 else m
        pats = {}
        for t in passF:
            par = ((rk // 2) * ((mfield - 1) // 2)) % 2 if pari.isprime(mfield) else 0
            pats[t.short] = p_patterns(mfield, rk, t.p, t.k, par=par)
        sv_ = [t for t in passF if pats[t.short][3]]
        surv_m[m] = (sv_, pats)
        desc = sorted(set("p = %d: f = %d, %s, %d pattern(s)" % (t.p, pats[t.short][0], "%d inert" % pats[t.short][1] if pats[t.short][2] else "%d pair(s)" % pats[t.short][1], len(pats[t.short][3])) for t in passF))
        P("| %d | %d | %d | %d | %d | %s | %d |" % (m, int(pari.eulerphi(m)), rk, len(passT), len(passF), "; ".join(desc) or "–", len(sv_)))
    P("")
    assert not surv_m[141][0] and not surv_m[188][0] and not surv_m[282][0]
    assert sorted(t.short for t in surv_m[47][0]) == sorted(t.short for t, _ in adm47)
    P("**No rank-92 target is an ideal lattice over a cyclotomic field** (proved): an element of order 141 or 188 would have a power of "
      "order 47 acting fixed-point-freely, which forces k = 46 and p ∈ {5, 11, 13}; then f = ord_m(p) = 46 and p splits into two primes "
      "of degree 46 in ℚ(ζ_m), and the pattern condition for N𝔞 = p^46 with 𝔞 = 𝔞̄ (one prime with a = 1) violates Lemma P "
      "(an odd number of inert primes) or Lemma C (one conjugate pair would give k ∈ {0, 92}).  Rank 2 over ℚ(ζ₄₇) (m = 47, 94) is "
      "exactly the type 47-(2,0)-0 above."); P("")
    P("#### The genera of 47-(2,0)-0"); P("")
    P("Hermitian ℤ[ζ₄₇]-lattices of rank 2, trace form b(x, y) = Tr(h(x, y)) with h(L, L) ⊆ 𝔇⁻¹, unimodular at 47 (s = 0: "
      "symplectic type at 𝔓), unimodular at all primes ≠ p, 47, and L^#/L ≅ O/pO (p inert in ℚ(ζ₄₇), f = 46, a = 1).  Mass = "
      "standard mass × local factor at p; standard mass = 2^(1 − 2·23) |L(0, χ)| |ζ_(K⁺)(−1)| with exact L-values; local factor "
      "|U₂(Q)| / (|U₁(Q)|² Q) = Q − 1, Q = p^23 (verified for ℤ[ζ₃], p = 5, 11 in 'Checks').  A genus contains at least "
      "mass · 94 classes (Aut ⊇ μ₉₄; equality would need every class to have Aut = μ₉₄): an estimate of the number of lattices."); P("")
    sm = std_mass(47, 2)
    P("Exact values: L(0, χ) = %s, ζ_(K⁺)(−1) = %s (K⁺ = ℚ(ζ₄₇)⁺, degree 23), h⁻(47) = %d = h(ℚ(ζ₄₇)); standard mass = %s ≈ 10^%.2f." %
      (Lval(47, 1), Lval(47, 2), hminus(47), sm, l10(sm))); P("")
    P("| p | targets | primes over p | patterns | local factor at p | mass | classes ≥ mass·94 |"); P("|---|---|---|---|---|---|---|")
    masses = {}
    for p in (5, 7, 11, 13):
        f, g, sc, pats = p_patterns(47, 2, p, 46, par=1)
        nt = sum(1 for t, _ in adm47 if t.p == p)
        if not pats:
            P("| %d | 0 | f = %d, %s | none (Lemma D, odd f) | – | – | – |" % (p, f, "%d inert" % g if sc else "%d conjugate pair(s)" % g)); continue
        lam = pats[0][1]; assert len(pats) == 1 and lam == p ** 23 - 1
        mass = sm * lam; masses[p] = mass
        P("| %d | %d | f = %d, %s | %s | %d^23 − 1 ≈ 10^%.1f | ≈ 10^%.1f | ≈ 10^%.1f |" % (p, nt, f, "%d inert" % g if sc else "%d pair(s)" % g,
          ", ".join(str(x[0]) for x in pats), p, math.log10(lam), l10(mass), l10(mass) + math.log10(94)))
    P("")
    # ---------------------------------------------------------------- summary
    P("## Summary"); P("")
    nfpf3 = sum(1 for t in targets if any(x[0] == 3 and x[2] == 0 for x in t.sv))
    nfpf5 = sum(1 for t in targets if any(x[0] == 5 and x[2] == 0 for x in t.sv))
    P("* %d targets (p = 5: %d, 7: %d, 11: %d, 13: %d; k ≤ 46), 15 with a unique theta series (all p = 5).  The cheapest is (7; 18; 14, 46) "
      "(required γ = 9.616, 1 free parameter)." % (len(targets), nper[5], nper[7], nper[11], nper[13]))
    assert all(t.p == 11 for t, _ in big[(11, 9)])
    cntq = {q: sum(1 for t in targets if any(x[0] == q for x in t.sv)) for q in (2, 3, 5, 7, 11, 13)}
    ty1113 = sorted(set((q, nq, n1) for (q, nq), adm in big.items() if adm and q in (11, 13) for n1 in [92 - (q - 1) * nq]))
    P("* Possible prime orders (number of targets with a surviving type): q = 2: %d, 3: %d, 5: %d, 7: %d, 11: %d, 13: %d; types for q = 11, 13: %s (11-(9,2) only for p = 11 = q); "
      "q = 23 only as 23-(4,4)-4 (%d targets); q = 47 only as 47-(2,0)-0 (%d targets, all with k = 46, p ≠ 7); **no other prime q ≥ 17**."
      % (cntq[2], cntq[3], cntq[5], cntq[7], cntq[11], cntq[13], ", ".join("%d-(%d,%d)" % x for x in ty1113), len(adm23), len(adm47)))
    P("* Fixed-point-free elements of prime order: q = 2 (σ = −1) always; q = 3 for %d targets, q = 5 for %d (p = 5, k odd), q = 47 for %d."
      % (nfpf3, nfpf5, len(adm47)))
    P("* Hermitian rank ≤ 2: only rank 2 over ℤ[ζ₄₇] (k = 46, p = 5, 11, 13); one genus per p, masses ≈ 10^%.0f, 10^%.0f, 10^%.0f: "
      "**not enumerable**.  No target is an ideal lattice (rank 1 over ℤ[ζ_m], φ(m) = 92)." % (l10(masses[5]), l10(masses[11]), l10(masses[13])))
    P("* Lemma D now also for odd f (a valid test missing from the rank-72 script; it changes nothing at rank 72, checked).  At rank 92 "
      "it is what excludes 47-(2,0)-0 at p = 7 (T0 excludes it independently).")
    P("")
    P("## Shortlist of enumerations")
    P("")
    P("1. **Nothing of Hermitian rank ≤ 2 is enumerable**: the only such structure, rank 2 over ℤ[ζ₄₇] for the k = 46 targets, has genera "
      "of mass ≈ 10^%.0f (p = 5), 10^%.0f (p = 11), 10^%.0f (p = 13).  A search there must impose more symmetry (e.g. an invariant "
      "subgroup of the unitary group containing ζ₄₇, such as SL₂(47) or 47:23 acting through a representation of degree 92) instead of "
      "enumerating the genus; the type analysis does not exclude such lattices for the k = 46 targets at p = 5, 11, 13." % (l10(masses[5]), l10(masses[11]), l10(masses[13])))
    P("2. 23-(4,4)-4 (%d targets) and the q = 11, 13 types have Hermitian rank 4 or more (genera far larger)." % len(adm23))
    P("3. For the 15 rigid p = 5 targets the only large prime is 47 (for k = 46) and 23 (k = 45, 46); see §2–§3.")
    text = "\n".join(out)
    with open(OUT_MD92, "w") as fh: fh.write(text + "\n")
    print("wrote %s (%d lines)" % (OUT_MD92, len(out)))
    return text

if __name__ == "__main__":
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 92
    if n == 72:
        path = sys.argv[2] if len(sys.argv) > 2 else os.path.join(SCRATCH, "aut_types72.md")
        text = report72(path)
        ref = open(OUT_MD).read()
        assert text + "\n" == ref, "n = 72 output differs from results/aut_types72.md"
        print("n = 72: output written to %s; identical to results/aut_types72.md" % path)
    elif n == 92:
        report92()
    else:
        raise SystemExit("n must be 72 or 92")
