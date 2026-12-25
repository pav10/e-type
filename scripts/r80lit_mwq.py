#!/usr/bin/env python3
"""Rank-80 Mordell-Weil lattices E_42 : y^2 = x^3 + t^42 + 1 over F_{q^2}(t) for every prime power q = p^k = -1 mod 42
(p = 5 mod 6 not needed; q = 5 mod 6 and 42 | q+1).  E_42 is supersingular there; all fibres irreducible (II at the
roots of t^42+1, smooth at infinity, chi = 7), so MW(E_42) is even of rank 12 chi - 4 = 80, min >= 2 chi = 14, and
min = 14 (section (x, y) = (lam t^14, s^21), lam^3 = -1).

Method: E_42 pulled back by t = T^r (r = (q+1)/42) is Shioda's E_q : Y^2 = X^3 + T^(q+1) + 1, whose Mordell-Weil lattice
MW_q (rank 2q-2) is spanned (checked here: rank + overlattice test) by the unitary sections X = lam l1^((q+1)/3),
Y = eps l2^((q+1)/2), (l1; l2) rows of A in U_2(F_{q^2}).  Galois descent for F(T)/F(t) (Kummer, mu_r in F):
E_42(F(t)) = MW_q^{sigma}, sigma : T -> zeta_r T, and heights scale by r.  So MW(E_42) = (MW_q)^sigma with form / r.

Field: F_{q^2} with Zech logarithms (element 0 = zero, k+1 = g^k).
usage: r80lit_mwq.py p k [npoints] [seed]   -> results/r80lit_mwq_<q>_gram.json ; prints det, Smith form, min diag.
"""
import sys, os, json, random, time
import cypari2

p = int(sys.argv[1]); k = int(sys.argv[2])
q = p ** k; Q2 = q * q; M1 = Q2 - 1
assert (q + 1) % 42 == 0 and q % 6 == 5
r = (q + 1) // 42
NG = 2 * q - 2
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
SCR = os.environ.get("R80_SCRATCH", "/tmp/claude-0/s/163932664219/scratchpad/agentM")
pari = cypari2.Pari(); pari.allocatemem(4 * 10 ** 9)

# ---- Zech tables
pari("ff = ffgen(ffinit(%d, %d), 'a); g = ffprimroot(ff)" % (p, 2 * k))
# coefficient vectors of g^i, as integers in base p
pari("cf(z) = my(v = Vec(z.pol)); v = concat(vector(%d - #v), v); sum(j = 1, #v, lift(v[j]) * %d^(#v - j))" % (2 * k, p))
codes = [int(c) for c in pari("my(z = g^0, out = vector(%d)); for (i = 1, %d, out[i] = cf(z); z *= g); out" % (M1, M1))]
LOG = {c: i for i, c in enumerate(codes)}
def addcode(a, b):
    s = 0; m = 1
    while a or b:
        s += ((a % p + b % p) % p) * m; a //= p; b //= p; m *= p
    return s
ONE = codes[0]
ZECH = [None] * M1          # g^n + 1 = g^ZECH[n]  (None if zero)
for n in range(M1):
    c = addcode(codes[n], ONE)
    ZECH[n] = LOG.get(c) if c else None
def fmul(u, v): return 0 if (u == 0 or v == 0) else ((u - 1) + (v - 1)) % M1 + 1
def fadd(u, v):
    if u == 0: return v
    if v == 0: return u
    a, b = u - 1, v - 1
    z = ZECH[(b - a) % M1]
    return 0 if z is None else (a + z) % M1 + 1
NEG1 = M1 // 2 + 1
def fneg(u): return fmul(u, NEG1)
def fsub(u, v): return fadd(u, fneg(v))
def finv(u): return (-(u - 1)) % M1 + 1
def fpow(u, e): return (0 if e else 1) if u == 0 else ((u - 1) * e) % M1 + 1
def conj(u): return fpow(u, q)
def norm(u): return fmul(u, conj(u))
INT = [0]
for c in range(1, p): INT.append(fadd(INT[-1], 1))
def fint(c): return INT[c % p]

DX, DY = (q + 1) // 3, (q + 1) // 2
from math import comb
def linpow(a, b, d): return [fmul(fint(comb(d, j)), fmul(fpow(a, j), fpow(b, d - j))) for j in range(d + 1)]
def scal(c, poly): return [fmul(c, x) for x in poly]

def common_degree(X, Y):
    def strip(F):
        d = len(F) - 1; top = max([j for j in range(d + 1) if F[j]], default=-1)
        return F[:top + 1], d - top
    def gcd(A, B):
        A = A[:]; B = B[:]
        while B:
            while len(A) >= len(B) and A:
                c = fmul(A[-1], finv(B[-1])); sh = len(A) - len(B)
                for j in range(len(B)): A[sh + j] = fsub(A[sh + j], fmul(c, B[j]))
                while A and A[-1] == 0: A.pop()
            A, B = B, A
        return A
    if not any(X): A, mA = strip(Y); return (len(A) - 1) + mA
    if not any(Y): A, mA = strip(X); return (len(A) - 1) + mA
    A, mA = strip(X); B, mB = strip(Y)
    return (len(gcd(A, B)) - 1) + min(mA, mB)

CHI = (q + 1) // 6
def pairing(S, T):
    if S == T: return 2 * CHI
    return CHI - common_degree([fsub(u, v) for u, v in zip(S[0], T[0])], [fsub(u, v) for u, v in zip(S[1], T[1])])
def unitary_random(rng):
    while True:
        a = rng.randrange(Q2); b = rng.randrange(Q2)
        if fadd(norm(a), norm(b)) == 1: break
    e = fpow(2, (q - 1) * rng.randrange(q + 1))       # element 2 = g^1
    return ((a, b), (fmul(fneg(e), conj(b)), fmul(e, conj(a))))
def matmul2(A, B):
    return tuple(tuple(fadd(fmul(A[i][0], B[0][j]), fmul(A[i][1], B[1][j])) for j in range(2)) for i in range(2))
def section(A, lam, eps):
    (a, b), (c, d) = A
    return (tuple(scal(lam, linpow(a, b, DX))), tuple(scal(eps, linpow(c, d, DY))))
gp = lambda M: "[" + ";".join(",".join(str(v) for v in row) for row in M) + "]"

def main():
    NP = int(sys.argv[3]) if len(sys.argv) > 3 else NG + 40
    rng = random.Random(int(sys.argv[4]) if len(sys.argv) > 4 else 0)
    t0 = time.time()
    cube_m1 = [u for u in range(1, Q2) if fpow(u, 3) == NEG1]; assert len(cube_m1) == 3
    data = []; seen = set()
    while len(data) < NP:
        A = unitary_random(rng); lam = rng.choice(cube_m1); eps = rng.choice([1, NEG1])
        S = section(A, lam, eps)
        if S in seen: continue
        seen.add(S); data.append((A, lam, eps, S))
    pts = [d[3] for d in data]
    # check one section lies on the curve
    def pmul(A, B):
        R = [0] * (len(A) + len(B) - 1)
        for i, u in enumerate(A):
            if u:
                for j, v in enumerate(B):
                    if v: R[i + j] = fadd(R[i + j], fmul(u, v))
        return R
    S = pts[0]; rhs = pmul(pmul(S[0], S[0]), S[0]); rhs[0] = fadd(rhs[0], 1); rhs[-1] = fadd(rhs[-1], 1)
    assert pmul(S[1], S[1]) == rhs
    G = [[pairing(pts[i], pts[j]) if j <= i else 0 for j in range(NP)] for i in range(NP)]
    for i in range(NP):
        for j in range(i + 1, NP): G[i][j] = G[j][i]
    print("q=%d r=%d: %d sections, pairings (%.0fs)" % (q, r, NP, time.time() - t0), flush=True)
    pari("GG = %s" % gp(G))
    rk = int(pari("matrank(GG)")); print("rank of MW_q span:", rk, "(expected %d)" % NG, flush=True)
    assert rk == NG
    pari("ix = matindexrank(GG)[1]; GB = vecextract(GG, ix, ix); C = GB^-1 * vecextract(GG, ix, vector(#GG, i, i))")
    pari("Dn = denominator(C); H = mathnf(Dn * C) / Dn; H = H[, #H - %d + 1 .. #H]" % rk)
    pari("Gm = mattranspose(H) * GB * H; U = qflllgram(Gm, 1); Gm = mattranspose(U) * Gm * U; HU = H * U")
    print("MW_q span det =", pari("factor(matdet(Gm))"), " Smith:", pari("select(x -> x > 1, matsnf(Gm))"), flush=True)
    ix = [int(i) - 1 for i in pari("ix")]
    def matrix_of(img):
        Pm = [[pairing(img[i], pts[ix[kk]]) for i in range(NG)] for kk in range(NG)]
        pari("Pm = %s" % gp(Pm)); pari("X = GB^-1 * Pm; Mx = HU^-1 * X * HU")
        assert pari("denominator(Mx) == 1") and pari("Mx~ * Gm * Mx == Gm")
        return pari("Mx")
    # sigma = diag(zeta_r, 1)
    zeta = fpow(2, M1 // r) if r > 1 else 1
    B = ((zeta, 0), (0, 1))
    pari("Ms = %s" % matrix_of([section(matmul2(data[i][0], B), data[i][1], data[i][2]) for i in ix]))
    pari("K = matkerint(Ms - matid(#Ms)); Gf = K~ * Gm * K / %d; Gf = qflllgram(Gf, 1)~ * Gf * qflllgram(Gf, 1)" % r)
    n = int(pari("#K"))
    print("fixed sublattice rank %d, integral %s, even %s" % (n, pari("denominator(Gf) == 1"),
          pari("vecsum(vector(#Gf, i, Gf[i,i] % 2)) == 0")), flush=True)
    det = pari("matdet(Gf)")
    print("MW(E_42) over F_{%d^2}: rank %d det %s, Smith %s, min diag %s" % (q, n, pari("factor(%s)" % det),
          pari("select(x -> x > 1, matsnf(Gf))"), pari("vecmin(vector(#Gf, i, Gf[i,i]))")), flush=True)
    gam = 14 / float(det) ** (1 / n)
    print("gamma (min 14) = %.4f" % gam)
    # overlattice (Norton) for the MW_q span: D = radical mod p, gens = 2 random unitary substitutions + omega
    Gens = []
    for _ in range(2):
        Bx = unitary_random(rng)
        Gens.append(matrix_of([section(matmul2(data[i][0], Bx), data[i][1], data[i][2]) for i in ix]))
    w3 = [u for u in range(2, Q2) if fpow(u, 3) == 1][0]
    Gens.append(matrix_of([(tuple(fmul(w3, v) for v in pts[i][0]), pts[i][1]) for i in ix]))
    json.dump({"q": q, "r": r, "rank": n, "det": str(det), "det_factored": str(pari("factor(%s)" % det)),
               "gamma": gam, "G": [[int(c) for c in row] for row in pari("Vec(Gf~)")]},
              open(os.path.join(ROOT, "results", "r80lit_mwq_%d_gram.json" % q), "w"))
    pari("Rk = matker(Gm * Mod(1, %d))" % p); dimD = int(pari("#Rk"))
    elem = bool(pari("my(s = select(x -> x > 1, matsnf(Gm))); #s == 0 || vecmax(s) == %d" % p))
    print("MW_q discriminant p-elementary:", elem, " dim D =", dimD, flush=True)
    if not elem or dimD == 0: return
    for kk, Mx in enumerate(Gens): pari("dd%d = matinverseimage(Rk, %s * Mod(1,%d) * Rk)" % (kk, Mx, p))
    pari("spin(v, gl) = { my(W = matimage(Mat(v))); my(ch = 1); while (ch, ch = 0; my(n0 = #W); "
         "for (kk = 1, #gl, W = matimage(concat(W, gl[kk] * W))); if (#W > n0, ch = 1)); #W }")
    # Norton's criterion with kernels of dim <= KMAX: every line of ker(h - lam) spins to D, and one vector of
    # ker(h^T - lam) spins to D^*  (valid for any kernel dimension: a proper submodule W meeting ker trivially has
    # W^perp containing all of ker(h^T - lam), since dim ker on D/W = dim ker on D).
    KMAX = int(os.environ.get("KMAX", "3"))
    for gl in (["dd0", "dd1"], ["dd0", "dd1", "dd2"]):
        pari("gl = [%s]; glt = [%s]" % (",".join(gl), ",".join(g + "~" for g in gl)))
        done = False
        for trial in range(400):
            pari("h = sum(a = 1, #gl, random(%d) * gl[a]) + sum(a = 1, #gl, sum(b = 1, #gl, random(%d) * gl[a] * gl[b]))" % (p, p))
            for lam in range(p):
                kd = int(pari("#matker(h - %d)" % lam))
                if 1 <= kd <= KMAX:
                    pari("Kk = matker(h - %d)" % lam)
                    # one representative per line: first nonzero coordinate = 1
                    pari("lns = List(); forvec(c = vector(%d, i, [0, %d]), my(j = 1); while (j <= #c && c[j] == 0, j++); "
                         "if (j <= #c && c[j] == 1, listput(lns, Kk * c~)))" % (kd, p - 1))
                    d1 = int(pari("vecmin(vector(#lns, i, spin(lns[i], gl)))"))
                    d2 = int(pari("spin(matker(h~ - %d)[, 1], glt)" % lam))
                    print("Norton (%d gens) trial %d: kernel dim %d, min spin over all lines %d, dual spin %d (dim D %d)"
                          % (len(gl), trial, kd, d1, d2, dimD), flush=True)
                    if d1 < dimD: print("  a line spins to a proper submodule of dim", d1, "-> REDUCIBLE for these gens"); done = True
                    elif d2 == dimD: print("D irreducible => span = MW_q"); return
                    break
            if done: break
    print("Norton inconclusive")

if __name__ == "__main__":
    main()
