#!/usr/bin/env python3
"""Build Shioda's Mordell-Weil lattice MW92: E : y^2 = x^3 + t^48 + 1 over F_{47^2}(t).

Homogeneous model: f(t,s) = t^48 + s^48 (degree 48 = 6*chi, chi = 8); x, y homogeneous of degree 16, 24.
All fibres are irreducible (type II at the 48 roots of f, smooth at infinity), so the height pairing is
    <P,Q> = chi + (P.O) + (Q.O) - (P.Q),   <P,P> = 2 chi + 2 (P.O).
Polynomial sections (P.O = 0) have height 16.  They come from the unitary group: for A = (l1; l2) in U_2(F_{p^2})
(conjugation = Frobenius c -> c^47) one has l1^48 + l2^48 = t^48 + s^48, so
    x = lam * l1^16,  y = eps * l2^24,   lam^3 = -1, eps^2 = 1
is a section.  P.Q (P != Q, both polynomial) = total degree of the common zero locus of (x_P - x_Q, y_P - y_Q)
on P^1, counted with multiplicity (sections avoid the singular points of the fibres).

Output: results/r92lit_mw92_gram.json with an LLL-reduced Gram matrix of the span of the points.
usage: r92lit_mw92_build.py [npoints] [seed]
"""
import sys, os, json, random, time
import cypari2

P = 47
Q2 = P * P
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")

# ---- F_{47^2} = F_47[i], i^2 = -1 (47 = 3 mod 4); elements are ints a + 47 b  ->  log tables
def mul_pair(u, v):
    a, b = u; c, d = v
    return ((a * c - b * d) % P, (a * d + b * c) % P)
def enc(u): return u[0] + P * u[1]
def dec(n): return (n % P, n // P)
# find a generator
def order_ok(g):
    x = (1, 0)
    for k in range(1, Q2 - 1):
        x = mul_pair(x, g)
        if x == (1, 0): return False
    return True
gen = None
for a in range(P):
    for b in range(1, P):
        if order_ok((a, b)): gen = (a, b); break
    if gen: break
EXP = [0] * (2 * Q2); LOG = [None] * Q2
x = (1, 0)
for k in range(Q2 - 1):
    EXP[k] = enc(x); LOG[enc(x)] = k; x = mul_pair(x, gen)
for k in range(Q2 - 1, 2 * Q2): EXP[k] = EXP[k - (Q2 - 1)]
def fadd(u, v): return ((u % P + v % P) % P) + P * (((u // P) + (v // P)) % P)
def fneg(u): return ((-(u % P)) % P) + P * ((-(u // P)) % P)
def fsub(u, v): return fadd(u, fneg(v))
def fmul(u, v):
    if u == 0 or v == 0: return 0
    return EXP[LOG[u] + LOG[v]]
def finv(u): return EXP[(Q2 - 1 - LOG[u]) % (Q2 - 1)]
def fpow(u, e):
    if u == 0: return 0 if e else 1
    return EXP[(LOG[u] * e) % (Q2 - 1)]
def conj(u): return fpow(u, P)
def norm(u): return fmul(u, conj(u))      # in F_47

# ---- homogeneous polynomials as coefficient lists c[k] = coeff of t^k s^(d-k)
BIN = [[1]]
for n in range(1, 25): BIN.append([1] + [(BIN[-1][k - 1] + BIN[-1][k]) % P for k in range(1, n)] + [1])
def linpow(a, b, d):            # (a t + b s)^d
    return [fmul(BIN[d][k] % P, fmul(fpow(a, k), fpow(b, d - k))) for k in range(d + 1)]
def scal(c, poly): return [fmul(c, x) for x in poly]

def common_degree(X, Y):
    """degree of the common zero scheme on P^1 of two homogeneous polys (not both zero)."""
    def strip(F):  # affine poly in t (lowest degree first) and its multiplicity at infinity (s = 0)
        d = len(F) - 1; top = max([k for k in range(d + 1) if F[k]], default=-1)
        return F[:top + 1], d - top
    def gcd(A, B):
        A = A[:]; B = B[:]
        while B:
            # A mod B
            while len(A) >= len(B) and A:
                c = fmul(A[-1], finv(B[-1])); sh = len(A) - len(B)
                for k in range(len(B)): A[sh + k] = fsub(A[sh + k], fmul(c, B[k]))
                while A and A[-1] == 0: A.pop()
            A, B = B, A
        return A
    if not any(X): A, mA = strip(Y); return (len(A) - 1) + mA
    if not any(Y): A, mA = strip(X); return (len(A) - 1) + mA
    A, mA = strip(X); B, mB = strip(Y)
    G = gcd(A, B)
    return (len(G) - 1) + min(mA, mB)

def unitary_random(rng):
    """random A in U_2: rows (a, b), (-e conj b, e conj a) with N(a) + N(b) = 1, N(e) = 1."""
    while True:
        a = rng.randrange(Q2); b = rng.randrange(Q2)
        if fadd(norm(a), norm(b)) == 1: break
    e = EXP[(P - 1) * rng.randrange(P + 1)]           # norm-1 element (order | 48)
    return (a, b), (fmul(fneg(e), conj(b)), fmul(e, conj(a)))

def main():
    NP = int(sys.argv[1]) if len(sys.argv) > 1 else 200
    rng = random.Random(int(sys.argv[2]) if len(sys.argv) > 2 else 0)
    t0 = time.time()
    cube_m1 = [u for u in range(1, Q2) if fpow(u, 3) == fneg(1)]
    assert len(cube_m1) == 3
    f = [1] + [0] * 47 + [1]
    pts = []; seen = set()
    while len(pts) < NP:
        (a, b), (c, d) = unitary_random(rng)
        lam = rng.choice(cube_m1); eps = rng.choice([1, fneg(1)])
        X = scal(lam, linpow(a, b, 16)); Y = scal(eps, linpow(c, d, 24))
        key = (tuple(X), tuple(Y))
        if key in seen: continue
        # check on curve: Y^2 = X^3 + f
        def pmul(A, B):
            R = [0] * (len(A) + len(B) - 1)
            for i, u in enumerate(A):
                if u:
                    for j, v in enumerate(B):
                        if v: R[i + j] = fadd(R[i + j], fmul(u, v))
            return R
        lhs = pmul(Y, Y); rhs = pmul(pmul(X, X), X); rhs = [fadd(rhs[k], f[k]) for k in range(49)]
        assert lhs == rhs
        seen.add(key); pts.append((X, Y))
    print("%d polynomial sections  (%.1fs)" % (NP, time.time() - t0), flush=True)
    G = [[0] * NP for _ in range(NP)]
    for i in range(NP):
        G[i][i] = 16
        for j in range(i):
            X = [fsub(u, v) for u, v in zip(pts[i][0], pts[j][0])]
            Y = [fsub(u, v) for u, v in zip(pts[i][1], pts[j][1])]
            G[i][j] = G[j][i] = 8 - common_degree(X, Y)
    print("pairings done  (%.1fs)" % (time.time() - t0), flush=True)
    pari = cypari2.Pari(); pari.allocatemem(2 * 10 ** 9)
    pari("GG = %s" % ("[" + ";".join(",".join(str(v) for v in row) for row in G) + "]"))
    r = int(pari("matrank(GG)")); print("rank", r, flush=True)
    pari("ix = matindexrank(GG)[1]; GB = vecextract(GG, ix, ix); C = GB^-1 * vecextract(GG, ix, vector(#GG, i, i))")
    pari("Dn = denominator(C); H = mathnf(Dn * C) / Dn; H = H[, #H - %d + 1 .. #H]" % r)
    pari("Gm = mattranspose(H) * GB * H; U = qflllgram(Gm, 1); Gm = mattranspose(U) * Gm * U")
    det = pari("matdet(Gm)")
    print("span: rank %d det %s = %s, diag min %s, even %s" % (r, det, pari("factor(%s)" % det),
          pari("vecmin(vector(#Gm, i, Gm[i,i]))"), pari("vecsum(vector(#Gm,i,Gm[i,i]%2))==0")), flush=True)
    json.dump({"rank": r, "det": str(det), "npoints": NP, "G": str(pari("Gm"))},
              open(os.path.join(ROOT, "results", "r92lit_mw92_gram.json"), "w"))

if __name__ == "__main__":
    main()
