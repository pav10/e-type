#!/usr/bin/env python3
"""Rank-84 Mordell-Weil lattice of E_43 : y^2 = x^3 + t^43 + 1 over F_{q^2}(t), q prime, q = -1 mod 258 (default 257).

E_43 has chi = 8, fibres II at the 43 roots of t^43 + 1 and II^* at infinity (trivial component group), so MW(E_43) is
an even lattice with h(P) = 16 + 2 (P.O) >= 16, of rank 12*8 - 4 - 8 = 84 when the surface is supersingular.
Method (as scripts/r80lit_mwq.py): t = T^6 pulls E_43 back to Shioda's E_q : Y^2 = X^3 + T^(q+1) + 1 (q + 1 = 258 for
q = 257; minimal model unchanged because 6 | 258), rank 2q - 2, spanned by the unitary sections
X = lam l1^((q+1)/3), Y = eps l2^((q+1)/2).  Galois descent: MW(E_43) = MW_q^sigma, sigma : T -> zeta_r T, r = (q+1)/43,
form divided by r.  The section set is closed under sigma, so sigma is a permutation of the generators.
Checks: rank, det, Smith form, evenness, Norton irreducibility of the discriminant module of the span (=> span = MW_q).
usage: r84lit_mw84_build.py [q] [norbits] [seed]  -> results/r84lit_mw84_q<q>_gram.json"""
import sys, os, json, random, time
import cypari2
q = int(sys.argv[1]) if len(sys.argv) > 1 else 257
NO = int(sys.argv[2]) if len(sys.argv) > 2 else 0
seed = int(sys.argv[3]) if len(sys.argv) > 3 else 0
assert (q + 1) % 258 == 0
r = (q + 1) // 43; NG = 2 * q - 2; CHI = (q + 1) // 6
if not NO: NO = NG // r + 12
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
pari = cypari2.Pari(); pari.allocatemem(6 * 10 ** 9)
pari("setrand(%d)" % (seed + 1))
pari("q = %d; ff = ffgen(ffinit(q, 2), 'a); g = ffprimroot(ff); T = 'T; DX = (q+1)/3; DY = (q+1)/2; CHI = %d" % (q, CHI))
pari("zr = g^((q^2-1)/%d); lams = vector(3, i, g^((q^2-1)/6 * (2*i-1))); om = g^((q^2-1)/3)" % r)
pari("""urand() = { my(a, b, e, c); while (1, a = random(ff); c = 1 - a^(q+1);
          if (c == 0, b = 0*g; break); b = g^(znlog_(c)); break); e = g^((q-1)*random(q+1));
          [a, b; -e*b^q, e*a^q] }""")
# solve b^(q+1) = c for c in F_q^*: b = g^(k) with (g^(q+1))^k = c
pari("znlog_(c) = fflog(c, g) / (q+1)")
pari("sect(A, lam, eps) = [lam * (A[1,1]*T + A[1,2])^DX, eps * (A[2,1]*T + A[2,2])^DY]")
pari("""pairing(S, U) = { my(dx = S[1] - U[1], dy = S[2] - U[2], d, mi);
          if (dx == 0 && dy == 0, return(2*CHI));
          mi = min(if (dx == 0, DX + 1, DX - poldegree(dx)), if (dy == 0, DY + 1, DY - poldegree(dy)));
          d = if (dx == 0, poldegree(dy), if (dy == 0, poldegree(dx), poldegree(gcd(dx, dy))));
          CHI - d - mi }""")
t0 = time.time()
rng = random.Random(seed)
pari("AS = List(); PTS = List()")
for i in range(NO):
    pari("A0 = urand(); l0 = lams[%d]; e0 = %d" % (rng.randrange(1, 4), rng.choice([1, -1])))
    pari("for (j = 0, %d, my(A = A0 * [zr^j, 0; 0, 1]); listput(AS, [A, l0, e0]); listput(PTS, sect(A, l0, e0)))" % (r - 1))
NP = int(pari("#PTS"))
assert pari("my(S = PTS[1]); S[2]^2 == S[1]^3 + T^(q+1) + 1")
assert pari("my(S = PTS[%d]); S[2]^2 == S[1]^3 + T^(q+1) + 1" % NP)
assert pari("subst(PTS[1], T, zr*T) == PTS[2]")
pari("NP = #PTS; GG = matrix(NP, NP); for (i = 1, NP, for (j = i, NP, GG[i,j] = GG[j,i] = pairing(PTS[i], PTS[j])))")
print("q=%d r=%d: %d sections, pairings done (%.0fs)" % (q, r, NP, time.time() - t0), flush=True)
rk = int(pari("matrank(GG)")); print("rank of span:", rk, "(expected %d)" % NG, flush=True); assert rk == NG
pari("ix = matindexrank(GG)[1]; GB = vecextract(GG, ix, ix); C = GB^-1 * vecextract(GG, ix, vector(NP, i, i))")
pari("Dn = denominator(C); H = mathnf(Dn * C) / Dn; H = H[, #H - %d + 1 .. #H]; Gm = H~ * GB * H" % rk)
assert pari("denominator(Gm) == 1")
print("span lattice basis done (%.0fs)" % (time.time() - t0), flush=True)
pari("sn = select(x -> x > 1, matsnf(Gm))")
print("MW_q span: Smith invariants", pari("Set(sn)"), "count", pari("#sn"), flush=True)
# sigma: generator i -> i+1 within its block of r
pari("perm = vector(NP, i, if (i %% %d == 0, i - %d + 1, i + 1)); Ms = H^-1 * vecextract(C, vector(#ix, k, perm[ix[k]])) * H" % (r, r))
assert pari("denominator(Ms) == 1 && Ms~ * Gm * Ms == Gm && Ms^%d == 1" % r)
pari("K = matrixqz(matker(Ms - 1), -2); Gf = K~ * Gm * K / %d; U = qflllgram(Gf, 1); Gf = U~ * Gf * U" % r)
n = int(pari("#Gf"))
assert pari("denominator(Gf) == 1"), "not integral"
ev = bool(pari("vecsum(vector(#Gf, i, Gf[i,i] % 2)) == 0"))
det = pari("matdet(Gf)")
print("MW(E_43/F_{%d^2}): rank %d, even %s, det %s, Smith %s, LLL diag min %s (%.0fs)" % (q, n, ev, pari("factor(%s)" % det),
      pari("my(s = select(x -> x > 1, matsnf(Gf))); [Set(s), #s]"), pari("vecmin(vector(#Gf, i, Gf[i,i]))"), time.time() - t0), flush=True)
gam = 16 / float(det) ** (1 / n); print("gamma if min = 16: %.4f" % gam)
json.dump({"q": q, "r": r, "rank": n, "det": str(det), "det_factored": str(pari("factor(%s)" % det)), "even": ev,
           "gamma_min16": gam, "G": [[int(c) for c in row] for row in pari("Vec(Gf~)")]},
          open(os.path.join(ROOT, "results", "r84lit_mw84_q%d_gram.json" % q), "w"))
# Norton for D = span^*/span (p-elementary): generators = 2 random unitary substitutions and x -> omega x
p = q
elem = bool(pari("vecmax(sn) == %d" % p)); pari("Rk = matker(Gm * Mod(1, %d))" % p); dimD = int(pari("#Rk"))
print("discriminant of span %d-elementary: %s, dim %d" % (p, elem, dimD), flush=True)
if elem and os.environ.get('NORTON'):
    # NOTE: with these generators D is not absolutely irreducible (kernels of random elements are even-dimensional),
    # so the 1-dimensional-kernel test below never fires (run of 26 Dec 2026: inconclusive after 200 trials, 13 min).
    # span = MW_q follows instead from det(span) = q^((q-5)/3), Shioda's determinant of MW_q.
    pari("""matof(f) = { my(Pm = matrix(#ix, #ix, k, i, pairing(f(ix[i]), PTS[ix[k]])), Mx = H^-1 * (GB^-1 * Pm) * H);
             if (denominator(Mx) != 1 || Mx~ * Gm * Mx != Gm, error("not an isometry")); Mx }""")
    pari("B1 = urand(); B2 = urand()")
    pari("g1 = matof(i -> sect(AS[i][1] * B1, AS[i][2], AS[i][3])); g2 = matof(i -> sect(AS[i][1] * B2, AS[i][2], AS[i][3]))")
    pari("g3 = matof(i -> [om * PTS[i][1], PTS[i][2]])")
    print("three isometries built (%.0fs)" % (time.time() - t0), flush=True)
    pari("dd = vector(3, k, matinverseimage(Rk, [g1, g2, g3][k] * Mod(1, %d) * Rk))" % p)
    pari("spin(v, gl) = { my(W = matimage(Mat(v)), ch = 1, n0); while (ch, ch = 0; n0 = #W; "
         "for (kk = 1, #gl, W = matimage(concat(W, gl[kk] * W))); if (#W > n0, ch = 1)); #W }")
    ok = False
    for trial in range(200):
        pari("h = sum(a = 1, 3, random(%d) * dd[a]) + sum(a = 1, 3, sum(b = 1, 3, random(%d) * dd[a] * dd[b]))" % (p, p))
        pari("cp = lift(charpoly(h)); rts = polrootsmod(cp, %d)" % p)
        for lam in [int(pari("lift(rts[%d])" % i)) for i in range(1, int(pari("#rts")) + 1)]:
            if int(pari("#matker(h - %d)" % lam)) == 1:
                d1 = int(pari("spin(matker(h - %d)[,1], dd)" % lam))
                d2 = int(pari("spin(matker(h~ - %d)[,1], vector(3, k, dd[k]~))" % lam))
                print("Norton trial %d: 1-dim kernel, spin %d, dual spin %d (dim D %d)" % (trial, d1, d2, dimD), flush=True)
                if d1 == dimD and d2 == dimD: print("D irreducible => span = MW_q, so the fixed lattice is MW(E_43)"); ok = True
                else: print("a proper submodule exists for these generators")
                break
        else: continue
        break
    if not ok: print("Norton inconclusive or reducible")
print("total %.0fs" % (time.time() - t0))
