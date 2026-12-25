#!/usr/bin/env python3
"""Build Shioda's Mordell-Weil lattice MW80: E : y^2 = x^3 + t^42 + 1 over F_{41^2}(t)  (adapted from
scripts/r92lit_mw92_build.py + r92_mw92_action.py + r92lit_mw92_overlattice.py; generic in p = 5 mod 6).

Homogeneous model f(t,s) = t^(p+1) + s^(p+1), chi = (p+1)/6 = 7; polynomial sections x = lam*l1^(2chi), y = eps*l2^(3chi)
for (l1; l2) the rows of A in U_2(F_{p^2}) (conjugation = p-th power), lam^3 = -1, eps^2 = 1:
l1^(p+1) + l2^(p+1) = t^(p+1) + s^(p+1).  All fibres irreducible (II at roots of f, smooth at infinity), so
    <P,Q> = chi + P.O + Q.O - P.Q, height of polynomial section = 2 chi = 14.
Steps: (1) Gram of NP sections, basis of their span (LLL), rank / det / evenness / Smith form;
(2) matrices of U_2-substitutions and of x -> omega x on that basis (exact, M^T G M = G);
(3) overlattice test: action on D = L'^#/L' (= radical of G mod p) irreducible (Norton) => L' = E(K).
Output: results/r80_mw80_gram.json (Gram), <SCR>/mw80_action.json (G, SU_2 generators as words-ready matrices).
usage: r80lit_mw80_build.py [npoints] [seed]      env P (default 41)
"""
import sys, os, json, random, time
import cypari2

P = int(os.environ.get("P", "41"))
assert P % 6 == 5
Q2 = P * P
CHI = (P + 1) // 6
N = 2 * P - 2
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
SCR = os.environ.get("R80_SCRATCH", "/tmp/claude-0/s/163932664219/scratchpad/agentM")
os.makedirs(SCR, exist_ok=True)

# F_{p^2} = F_p[r], r^2 = NR (non-residue); element a + p*b
NR = next(a for a in range(2, P) if pow(a, (P - 1) // 2, P) == P - 1)
def mul_pair(u, v):
    a, b = u; c, d = v
    return ((a * c + NR * b * d) % P, (a * d + b * c) % P)
def enc(u): return u[0] + P * u[1]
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
_x = (1, 0)
for k in range(Q2 - 1):
    EXP[k] = enc(_x); LOG[enc(_x)] = k; _x = mul_pair(_x, gen)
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
def norm(u): return fmul(u, conj(u))

BIN = [[1]]
for n in range(1, 3 * CHI + 2): BIN.append([1] + [(BIN[-1][k - 1] + BIN[-1][k]) % P for k in range(1, n)] + [1])
def linpow(a, b, d): return [fmul(BIN[d][k] % P, fmul(fpow(a, k), fpow(b, d - k))) for k in range(d + 1)]
def scal(c, poly): return [fmul(c, x) for x in poly]

def common_degree(X, Y):
    def strip(F):
        d = len(F) - 1; top = max([k for k in range(d + 1) if F[k]], default=-1)
        return F[:top + 1], d - top
    def gcd(A, B):
        A = A[:]; B = B[:]
        while B:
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
    while True:
        a = rng.randrange(Q2); b = rng.randrange(Q2)
        if fadd(norm(a), norm(b)) == 1: break
    e = EXP[(P - 1) * rng.randrange(P + 1)]
    return ((a, b), (fmul(fneg(e), conj(b)), fmul(e, conj(a))))

def matmul2(A, B):
    return tuple(tuple(fadd(fmul(A[i][0], B[0][j]), fmul(A[i][1], B[1][j])) for j in range(2)) for i in range(2))
def det2(A): return fsub(fmul(A[0][0], A[1][1]), fmul(A[0][1], A[1][0]))

def section(A, lam, eps):
    (a, b), (c, d) = A
    return (tuple(scal(lam, linpow(a, b, 2 * CHI))), tuple(scal(eps, linpow(c, d, 3 * CHI))))

def pairing(S, T):
    if S == T: return 2 * CHI
    X = [fsub(u, v) for u, v in zip(S[0], T[0])]; Y = [fsub(u, v) for u, v in zip(S[1], T[1])]
    return CHI - common_degree(X, Y)

def pmul(A, B):
    R = [0] * (len(A) + len(B) - 1)
    for i, u in enumerate(A):
        if u:
            for j, v in enumerate(B):
                if v: R[i + j] = fadd(R[i + j], fmul(u, v))
    return R

gp = lambda M: "[" + ";".join(",".join(str(v) for v in row) for row in M) + "]"

def main():
    NP = int(sys.argv[1]) if len(sys.argv) > 1 else 180
    rng = random.Random(int(sys.argv[2]) if len(sys.argv) > 2 else 0)
    t0 = time.time()
    cube_m1 = [u for u in range(1, Q2) if fpow(u, 3) == fneg(1)]
    assert len(cube_m1) == 3
    f = [1] + [0] * P + [1]
    data = []; seen = set()
    while len(data) < NP:
        A = unitary_random(rng)
        lam = rng.choice(cube_m1); eps = rng.choice([1, fneg(1)])
        S = section(A, lam, eps)
        if S in seen: continue
        rhs = pmul(pmul(S[0], S[0]), S[0]); rhs = [fadd(rhs[k], f[k]) for k in range(P + 2)]
        assert pmul(S[1], S[1]) == rhs
        seen.add(S); data.append((A, lam, eps, S))
    pts = [d[3] for d in data]
    G = [[pairing(pts[i], pts[j]) for j in range(NP)] for i in range(NP)]
    print("p=%d chi=%d: %d sections, pairings (%.0fs)" % (P, CHI, NP, time.time() - t0), flush=True)
    pari = cypari2.Pari(); pari.allocatemem(2 * 10 ** 9)
    pari("GG = %s" % gp(G))
    r = int(pari("matrank(GG)")); print("rank", r, flush=True)
    assert r == N
    pari("ix = matindexrank(GG)[1]; GB = vecextract(GG, ix, ix); C = GB^-1 * vecextract(GG, ix, vector(#GG, i, i))")
    pari("Dn = denominator(C); H = mathnf(Dn * C) / Dn; H = H[, #H - %d + 1 .. #H]" % r)
    pari("Gm = mattranspose(H) * GB * H; U = qflllgram(Gm, 1); Gm = mattranspose(U) * Gm * U; HU = H * U")
    det = pari("matdet(Gm)")
    print("span: rank %d det %s = %s, diag min %s, even %s" % (r, det, pari("factor(%s)" % det),
          pari("vecmin(vector(#Gm, i, Gm[i,i]))"), pari("vecsum(vector(#Gm,i,Gm[i,i]%2))==0")), flush=True)
    print("Smith form (non-1 part):", pari("select(x -> x > 1, matsnf(Gm))"), flush=True)
    print("p*G^-1 integral:", pari("denominator(%d * Gm^-1) == 1" % P), " even:",
          pari("my(D = %d * Gm^-1); vecsum(vector(#D, i, D[i,i] %% 2)) == 0" % P), flush=True)
    json.dump({"curve": "y^2 = x^3 + t^%d + 1 over F_{%d^2}(t)" % (P + 1, P), "rank": r, "det": str(det),
               "det_factored": str(pari("factor(%s)" % det)), "npoints": NP, "seed": 0,
               "G": [[int(c) for c in row] for row in pari("Vec(Gm~)")]},
              open(os.path.join(ROOT, "results", "r80_mw80_gram.json" if P == 41 else "r80lit_mw%d_gram.json" % N), "w"))
    ix = [int(i) - 1 for i in pari("ix")]

    def matrix_of(img):
        Pm = [[pairing(img[i], pts[ix[k]]) for i in range(N)] for k in range(N)]
        pari("Pm = %s" % gp(Pm))
        pari("X = GB^-1 * Pm; M = HU^-1 * X * HU")
        assert pari("denominator(M) == 1"), "non-integral action"
        assert pari("M~ * Gm * M == Gm"), "action does not preserve the form"
        return [[int(c) for c in rr] for rr in pari("Vec(M~)")]
    def img_B(B): return [section(matmul2(data[i][0], B), data[i][1], data[i][2]) for i in ix]
    def rand_det(want1):
        while True:
            A = unitary_random(rng)
            if (det2(A) == 1) == want1: return A
    out = {"p": P, "G": [[int(c) for c in row] for row in pari("Vec(Gm~)")], "Bgens": [], "gens": []}
    while True:
        Bs = [rand_det(True), rand_det(True)]
        els = {((1, 0), (0, 1))}; fr = list(els)
        while fr:
            nf = []
            for X in fr:
                for Y in Bs:
                    Z = matmul2(X, Y)
                    if Z not in els: els.add(Z); nf.append(Z)
            fr = nf
        if len(els) == P * (P * P - 1): break
    print("SU_2 generators found, order", len(els), flush=True)
    for B in Bs:
        out["Bgens"].append([list(rr) for rr in B]); out["gens"].append(matrix_of(img_B(B)))
    while True:
        B = rand_det(False); d = det2(B); k = 1; w = d
        while w != 1: w = fmul(w, d); k += 1
        if k == P + 1: break
    out["gdet"] = matrix_of(img_B(B)); out["Bgdet"] = [list(rr) for rr in B]
    w3 = [u for u in range(2, Q2) if fpow(u, 3) == 1][0]
    out["omega"] = matrix_of([(tuple(fmul(w3, v) for v in pts[i][0]), pts[i][1]) for i in ix])
    out["field"] = {"NR": NR, "enc": "a + p*b = a + b*sqrt(NR)"}
    json.dump(out, open(SCR + "/mw%d_action.json" % N, "w"))
    print("action matrices written (%.0fs)" % (time.time() - t0), flush=True)

    # overlattice test (Norton) on D = radical of Gm mod p
    pari("Rk = matker(Gm * Mod(1, %d)); print(\"dim D = \", #Rk)" % P)
    gl = []
    for k, M in enumerate(out["gens"] + [out["gdet"], out["omega"]]):
        pari("Mb = %s" % gp(M))   # stored as rows of M
        pari("dd%d = matinverseimage(Rk, Mb * Mod(1,%d) * Rk)" % (k, P)); gl.append("dd%d" % k)
    pari("spin(v, gl) = { my(W = matimage(Mat(v))); my(ch = 1); while (ch, ch = 0; my(n0 = #W); "
         "for (k = 1, #gl, W = matimage(concat(W, gl[k] * W))); if (#W > n0, ch = 1)); #W }")
    pari("gl = [%s]; glt = [%s]" % (",".join(gl), ",".join(g + "~" for g in gl)))
    dimD = int(pari("#Rk")); ok = False
    for trial in range(300):
        pari("h = sum(k = 1, #gl, random(%d) * gl[k]) + sum(k = 1, #gl, sum(l = 1, #gl, random(%d) * gl[k] * gl[l]))" % (P, P))
        for lam in range(P):
            kd = int(pari("#matker(h - %d)" % lam))
            if kd in (1, 2):
                pari("K = matker(h - %d)" % lam)
                lines = ["K[, 1]"] if kd == 1 else ["K[, 1]"] + ["K[, 2] + %d * K[, 1]" % c for c in range(P)]
                d1 = min(int(pari("spin(%s, gl)" % v)) for v in lines)       # every nonzero kernel vector (up to scalars)
                d2 = int(pari("spin(matker(h~ - %d)[, 1], glt)" % lam))
                print("trial %d: h-%d %d-dim kernel; min spin %d, dual spin %d (dim D %d)" % (trial, lam, kd, d1, d2, dimD), flush=True)
                if d1 < dimD: print("REDUCIBLE: invariant subspace of dim", d1); return
                if d2 == dimD: ok = True
                break
        if ok: break
    print("D irreducible F_p[Aut]-module:", ok, " => L' = MW lattice" if ok else "")

if __name__ == "__main__":
    main()
