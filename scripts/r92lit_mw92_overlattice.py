#!/usr/bin/env python3
"""Is the span L' of the polynomial sections (det 47^14, r92lit_mw92_build.py) the whole Mordell-Weil lattice L?

L' <= L <= L'^*, and L/L' would be an isotropic subspace of D = L'^*/L' = F_47^14 (radical of Gram mod 47) that is
invariant under every automorphism of the elliptic surface.  We compute the action on D of a few automorphisms
(unitary substitutions (t,s) -> (t,s)B, B in U_2(F_47^2), and x -> omega x) and test D for irreducibility with
Norton's criterion.  D irreducible + nondegenerate discriminant form => no nonzero invariant isotropic subspace
=> L = L'.  (Exact arithmetic: PARI for linear algebra over Q and F_47.)
usage: r92lit_mw92_overlattice.py [npoints] [seed]
"""
import sys, os, random, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import r92lit_mw92_build as B
import cypari2

def section(a, b, c, d, lam, eps):
    return (B.scal(lam, B.linpow(a, b, 16)), B.scal(eps, B.linpow(c, d, 24)))

def pairing(S, T):
    if S == T: return 16
    X = [B.fsub(u, v) for u, v in zip(S[0], T[0])]; Y = [B.fsub(u, v) for u, v in zip(S[1], T[1])]
    return 8 - B.common_degree(X, Y)

def main():
    NP = int(sys.argv[1]) if len(sys.argv) > 1 else 200
    rng = random.Random(int(sys.argv[2]) if len(sys.argv) > 2 else 0)
    t0 = time.time()
    cube_m1 = [u for u in range(1, B.Q2) if B.fpow(u, 3) == B.fneg(1)]
    omega = [u for u in range(2, B.Q2) if B.fpow(u, 3) == 1][0]
    data = []; seen = set()
    while len(data) < NP:
        (a, b), (c, d) = B.unitary_random(rng)
        lam = rng.choice(cube_m1); eps = rng.choice([1, B.fneg(1)])
        S = section(a, b, c, d, lam, eps)
        k = (tuple(S[0]), tuple(S[1]))
        if k in seen: continue
        seen.add(k); data.append(((a, b, c, d, lam, eps), S))
    pts = [S for _, S in data]
    pari = cypari2.Pari(); pari.allocatemem(2 * 10 ** 9)
    G = [[pairing(pts[i], pts[j]) if j <= i else 0 for j in range(NP)] for i in range(NP)]
    for i in range(NP):
        for j in range(i + 1, NP): G[i][j] = G[j][i]
    tomat = lambda M: "[" + ";".join(",".join(str(v) for v in row) for row in M) + "]"
    pari("GG = %s" % tomat(G))
    pari("ix = matindexrank(GG)[1]; GB = vecextract(GG, ix, ix); C = GB^-1 * vecextract(GG, ix, vector(#GG, i, i))")
    pari("Dn = denominator(C); H = mathnf(Dn * C) / Dn; H = H[, #H - 91 .. #H]")
    pari("Gm = mattranspose(H) * GB * H; U = qflllgram(Gm, 1); Bas = H * U; Gm = mattranspose(Bas) * GB * Bas")
    print("L': det", pari("factor(matdet(Gm))"), " (%.0fs)" % (time.time() - t0), flush=True)
    ix = [int(v) - 1 for v in pari("ix")]
    # radical of Gm mod 47 (= 47 L'^* / 47 L' inside L'/47 L')
    pari("Rk = matker(Gm * Mod(1, 47)); print(\"dim D = \", #Rk)")

    def gen_matrix(act):
        """matrix of an automorphism on L' in the basis Bas, restricted to D (14 x 14 over F_47)."""
        imgs = [act(data[i][0]) for i in ix]
        Pg = [[pairing(imgs[k], pts[j]) for j in ix] for k in range(92)]     # <g P_k, P_j>
        pari("Pg = %s" % tomat(Pg))
        pari("Mg = GB^-1 * mattranspose(Pg)")                    # column k = coords of g P_k in P_ix basis
        pari("Mb = Bas^-1 * Mg * Bas")
        assert int(pari("denominator(Mb)")) == 1
        assert pari("mattranspose(Mb) * Gm * Mb == Gm")
        pari("Mr = matinverseimage(Rk, Mb * Mod(1,47) * Rk)")       # action on D in basis Rk
        return pari("Mr")

    def subst(Bm):
        (p, q), (r, s) = Bm
        def act(par):
            a, b, c, d, lam, eps = par
            # l(t,s) = a t + b s ; l((t,s)B) = (a p + b r) t + (a q + b s) s   with B = [[p, q], [r, s]]
            na = B.fadd(B.fmul(a, p), B.fmul(b, r)); nb = B.fadd(B.fmul(a, q), B.fmul(b, s))
            nc = B.fadd(B.fmul(c, p), B.fmul(d, r)); nd = B.fadd(B.fmul(c, q), B.fmul(d, s))
            return section(na, nb, nc, nd, lam, eps)
        return act
    gens = []
    for _ in range(3):
        gens.append(gen_matrix(subst(B.unitary_random(rng))))
    gens.append(gen_matrix(lambda par: section(par[0], par[1], par[2], par[3], B.fmul(omega, par[4]), par[5])))
    print("generators on D computed  (%.0fs)" % (time.time() - t0), flush=True)
    for k, g in enumerate(gens): pari("g%d = %s" % (k, g))
    ng = len(gens)
    pari("spin(v, gl) = { my(W = matimage(Mat(v))); my(ch = 1); while (ch, ch = 0; my(n0 = #W); "
         "for (k = 1, #gl, W = matimage(concat(W, gl[k] * W))); if (#W > n0, ch = 1)); #W }")
    pari("gl = [%s]; glt = [%s]" % (",".join("g%d" % k for k in range(ng)), ",".join("g%d~" % k for k in range(ng))))
    # Norton: random algebra elements, eigenvalue with 1-dim eigenspace
    ok = False
    for trial in range(200):
        pari("h = sum(k = 1, #gl, random(47) * gl[k]) + sum(k = 1, #gl, sum(l = 1, #gl, random(47) * gl[k] * gl[l]))")
        for lam in range(47):
            kd = int(pari("#matker(h - %d)" % lam))
            if kd in (1, 2):
                pari("K = matker(h - %d); Kt = matker(h~ - %d)" % (lam, lam))
                lines = ["K[, 1]"] if kd == 1 else ["K[, 1]"] + ["K[, 2] + %d * K[, 1]" % c for c in range(47)]
                d1 = min(int(pari("spin(%s, gl)" % v)) for v in lines)       # every nonzero kernel vector
                d2 = int(pari("spin(Kt[, 1], glt)"))
                print("trial %d: h - %d has %d-dim kernel; min spin dim over kernel %d; dual spin %d" % (trial, lam, kd, d1, d2), flush=True)
                if d1 < 14:
                    print("REDUCIBLE: invariant subspace of dim", d1); return
                if d2 == 14:
                    ok = True
                break
        if ok: break
    print("D is an irreducible F_47[Aut]-module:", ok)
    print("discriminant form nondegenerate (D = L'^*/L' by construction); hence L = L' if irreducible.")

if __name__ == "__main__":
    main()
