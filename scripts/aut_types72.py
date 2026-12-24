#!/usr/bin/env python3
"""Types of automorphisms of prime order q of the rank-72 prime-level targets (PLAN 8.26), after
Nebe, "Automorphisms of extremal unimodular lattices in dimension 72" (arXiv:1409.8473), Section 3.

Setting.  L even of rank n, p L^* < L, det L = p^k, min L >= m, min L^* >= m'/p (p = 1: L unimodular).
sigma in Aut(L) of prime order q, F = L ∩ ker(sigma - 1) (rank n1), Z = L ∩ F^perp (a Z[zeta_q]-lattice of rank nq),
n = n1 + (q - 1) nq, [L : F + Z] = q^s.  Type: q-(nq, n1)-s.  Write det F = q^s p^kF, det Z = q^s p^kZ.

Necessary conditions implemented (proofs in results/aut_types72.md, "Lemmas"):
  A  s <= min(n1, nq); kF + kZ = k, 0 <= kF <= n1, 0 <= kZ <= (q-1) nq.
  B  q odd, q != p:  s = nq (mod 2).           q = p odd:  kZ + s = nq (mod 2).       q = 2 (p odd): s = n1 = nq (mod 2).
  C  q != p, q odd: kZ = f * sum a_P (0 <= a_P <= nq) with f = ord_q(p), and a_P = a_conj(P): if f is odd, 2f | kZ.
  D  q != p, q odd, s = 0, f even: kZ/f = (nq/2)(q-1)/2 (mod 2)   (norm-residue symbol of det of the Hermitian form).
  E  q != p, p, q odd: the genus of even lattices of rank n1 with discriminant group F_q^s + F_p^kF exists (oddity formula).
  H  Hermite: with G = F or Z, N = rank, kG:   m <= gamma_N (q^s p^kG)^(1/N)   and   m'/p <= gamma_N (q^s p^-kG)^(1/N)
     (the second is for L^* ∩ QG, of determinant q^s p^-kG and minimum >= m'/p).
     gamma_N <= exact value (N <= 8, N = 24), Cohn-Elkies (9 <= N <= 36, table of math/0110009, m = 6), Levenshtein (N > 36).
  T  q odd, theta series known (p = 1 or 5): theta_F = theta_L (mod q) coefficientwise, same for L^*(p) and (L^* ∩ QF)(p).
     T0: n1 = 0 needs all coefficients = 0 mod q.
     T1: the number of vectors of norm <= R of F is >= 1 + sum of the least even residues, and <= (1 + 2 sqrt(R/m))^n1
         (ball packing); for n1 <= 8 the number of minimal vectors is <= the lattice kissing number (Watson).

Also: exact L-values / masses of the Hermitian genera of the surviving fixed-point-free types, and the list of cyclotomic fields
Q(zeta_m), phi(m) = 72 or 36, over which a target can be a Hermitian lattice of rank 1 or 2.

Usage:  python3 scripts/aut_types72.py     (a few seconds; checks on Leech and Gamma72, the three p = 5 targets, p = 7 (28;18,28)
                                            without T, masses; prints and writes results/aut_types72.md)
"""
import sys, os, math, itertools
from fractions import Fraction as Fr
import cypari2

pari = cypari2.Pari()
pari.allocatemem(10 ** 9, silent=True)
HERE = os.path.dirname(os.path.abspath(__file__))
OUT_MD = os.path.join(HERE, "..", "results", "aut_types72.md")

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

def even_genus_exists(n, comps):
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

# ------------------------------------------------------------------------------------------------ the analysis
class Target:
    def __init__(self, name, n, p, k, m, mp, A=None, B=None):
        self.name, self.n, self.p, self.k, self.m, self.mp, self.A, self.B = name, n, p, k, m, mp, A, B
        self.mdual = Fr(mp, p)                       # lower bound for min L^*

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
    if q == 2 or t.A is None: return None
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

def survivors(t, use_theta=True):
    res = {}
    for q in primes_for(t.n):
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

def p_patterns(m, n, p, k):
    """p not dividing m.  Possible (a_P) for a Hermitian Z[zeta_m]-lattice of rank n with L^*/L = sum (O/P)^(a_P) of F_p-dimension k.
    Returns (f, npairs_or_ninert, selfconj, list of (pattern, local mass factor)); pattern = tuple of a over pairs {P, conj P}
    resp. over the inert primes of K^+."""
    f = order(p, m); g = int(pari.eulerphi(m)) // f
    selfconj = any(pow(p, e, m) == m - 1 for e in range(1, f + 1))
    res = []
    if selfconj:
        Q = p ** (f // 2)
        for pat in itertools.product(range(n + 1), repeat=g):
            if f * sum(pat) == k and sum(pat) % 2 == 0:
                lam = 1
                for a in pat: lam *= ubin(n, a, Q)
                res.append((pat, lam))
        return f, g, True, res
    for pat in itertools.product(range(n + 1), repeat=g // 2):
        if 2 * f * sum(pat) == k:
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

if __name__ == "__main__":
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
    with open(OUT_MD, "w") as fh: fh.write(text + "\n")
    print(text)
