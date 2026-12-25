#!/usr/bin/env python3
"""Rank 80: the principal family of 5-modular ideal lattices over Q(zeta_m), 5 | m, phi(m) = 80.

results/aut_types80.md (section 5) shows that the target (5; 40; 20, 20) may be an ideal lattice (J, Tr(a x conj y)) over
Q(zeta_m) for m in {165, 200, 220, 300} with 5 ramified.  For m = 165, 200, 300 the ideal  a J conj(J) D = 𝔞  is forced to be
(sqrt 5) (Lemma C: 𝔞 = conj 𝔞 divides (5), N𝔞 = 5^40); for m = 220 this is one of five patterns.  With 𝔞 = (sqrt 5):
a = beta a0, beta = 2 - zeta5 - zeta5^-1 (totally positive, generates (sqrt 5) in Q(sqrt 5)), and M = (J, b_a0) is an even
unimodular ideal lattice (K/K+ is unramified at all finite primes because m is not a prime power, so b_a0 is even).

This script treats the principal classes J = O only:  a0 totally positive in K+, a0 O = D^-1,  modulo totally positive
units that are squares (norms).  Units used: the real cyclotomic units xi_a = zeta^((1-a)/2) (1 - zeta^a)/(1 - zeta) and -1
(a subgroup of finite index of the units; if the index is even some principal classes may be missed — stated in the output).
For every such a the Gram matrix of L = (O, Tr(beta a0 x conj y)) in the power basis is computed exactly, checked
(integral, even, det 5^40, 5 L^* in L), LLL-reduced, and a vector of norm < 20 (exact) kills the target.

Usage: python3 scripts/r80_ideal.py [m ...]     (default 165 300 200 220); writes results/r80_ideal.json
"""
import sys, os, json, math, itertools
import cypari2
pari = cypari2.Pari(); pari.allocatemem(2 * 10 ** 9); pari.set_real_precision(80)
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "results", "r80_ideal.json")

pari("""r80emb(a, m, k) = subst(lift(a), 'x, exp(2 * Pi * I * k / m))""")
pari("""r80gram(al, m) = my(P = polcyclo(m), n = poldegree(P), t = vector(2 * n - 1, d, trace(al * Mod('x, P)^(d - n))));
        matrix(n, n, i, j, t[i - j + n])""")


def analyse_field(m, maxcand=256):
    P = pari.polcyclo(m); n = int(pari.poldegree(P))
    assert n == 80 and m % 5 == 0
    z = pari("Mod('x, polcyclo(%d))" % m)
    ks = [k for k in range(1, m // 2 + 1) if math.gcd(k, m) == 1]          # one embedding per real place of K+
    assert len(ks) == 40

    def emb(a, k): return complex(pari("r80emb")(a, m, k))
    delta = pari("Mod(deriv(polcyclo(%d)), polcyclo(%d))" % (m, m))
    # make 1/delta real by a root of unity, or by a purely imaginary unit
    inv = 1 / delta; rho = None
    for t in range(2 * m):
        for sg in (1, -1):
            c = sg * z ** t * inv
            if all(abs(emb(c, k).imag) <= 1e-9 * abs(emb(c, k)) for k in ks):
                rho = sg * z ** t; break
        if rho is not None: break
    imag_unit = None
    if rho is None:
        for a in range(1, m):
            d = m // math.gcd(a, m)
            if len(pari.factor(d)[0]) > 1:
                w = z ** a - z ** (-a)
                for t in range(2 * m):
                    c = z ** t * w * inv
                    if all(abs(emb(c, k).imag) <= 1e-9 * abs(emb(c, k)) for k in ks):
                        rho = z ** t * w; imag_unit = a; break
            if rho is not None: break
    assert rho is not None
    a1 = rho * inv
    assert abs(int(pari.norm(rho))) == 1 if imag_unit else True
    z5 = z ** (m // 5); beta = 2 - z5 - z5 ** -1
    # real cyclotomic units and -1
    h = int(pari("lift(Mod(2, %d)^-1)" % m)) if m % 2 else None
    units = [pari(-1)]; names = ["-1"]
    for a in range(2, m // 2 + 1):
        if math.gcd(a, m) != 1: continue
        e = (h * (1 - a)) % m if m % 2 else ((1 - a) // 2) % m
        xi = z ** e * (1 - z ** a) / (1 - z)
        if all(abs(emb(xi, k).imag) <= 1e-9 * abs(emb(xi, k)) for k in ks):
            units.append(xi); names.append("xi_%d" % a)
    sgn = lambda a: [0 if emb(a, k).real > 0 else 1 for k in ks]
    S = pari.matrix(len(units), 40, [x for u in units for x in sgn(u)])
    rkS = int(pari.matrank(pari("Mod(1,2)") * S))
    # rank of the unit subgroup mod squares is at most 40 (= 39 + 1); the cyclotomic units have full rank, so log-rank check:
    L = pari.matrix(len(units) - 1, 39, [math.log(abs(emb(u, k).real)) for u in units[1:] for k in ks[:39]])
    rk_log = int(pari.matrank(pari("(M) -> round(M * 10^6)")(L)))
    sa = pari("(v) -> Mod(1,2) * v")(pari.vector(40, sgn(a1)))
    St = pari("(M) -> Mod(1,2) * mattranspose(M)")(S)
    sol = pari.matinverseimage(St, pari("(v) -> v~")(sa))
    res = dict(m=m, units=len(units), unit_log_rank=rk_log, sign_rank=rkS, imag_unit=imag_unit)
    if len(sol) == 0:
        res["principal_totally_positive"] = False
        return res
    c = [int(pari.lift(x)) for x in sol]
    a0 = a1
    for ci, u in zip(c, units):
        if ci: a0 = a0 * u
    assert all(emb(a0, k).real > 0 for k in ks)
    ker = pari.matker(St)
    kdim = len(ker)
    res["principal_totally_positive"] = True; res["kernel_dim"] = kdim
    # totally positive units mod squares in the span
    tp = []
    for bits in itertools.product((0, 1), repeat=kdim):
        if len(tp) >= maxcand: break
        u = pari(1)
        v = [0] * len(units)
        for b, j in zip(bits, range(kdim)):
            if b:
                for i in range(len(units)): v[i] ^= int(pari.lift(ker[j][i]))
        for vi, uu in zip(v, units):
            if vi: u = u * uu
        tp.append(u)
    res["candidates"] = len(tp); res["candidates_total"] = 2 ** kdim
    out = []
    for idx, u in enumerate(tp):
        al = beta * a0 * u
        G = pari("r80gram")(al, m)
        assert all(pari.denominator(G[i][j]) == 1 for i in range(80) for j in range(80))
        assert all(int(G[i][i]) % 2 == 0 for i in range(80))
        dt = pari.matdet(G)
        assert dt == 5 ** 40, pari.factor(dt)
        Gd = 5 * G ** -1
        assert all(pari.denominator(Gd[i][j]) == 1 for i in range(80) for j in range(80))
        U = pari.qflllgram(G); R = pari.mattranspose(U) * G * U
        m1 = min(int(R[i][i]) for i in range(80))
        U2 = pari.qflllgram(Gd); R2 = pari.mattranspose(U2) * Gd * U2
        m2 = min(int(R2[i][i]) for i in range(80))
        out.append(dict(i=idx, lll_min_L=m1, lll_min_dual5=m2, killed=(m1 < 20 or m2 < 20)))
        print("m=%d cand %d: LLL min L <= %d, min L*(5) <= %d" % (m, idx, m1, m2), flush=True)
    res["lattices"] = out
    return res


def main():
    ms = [int(x) for x in sys.argv[1:]] or [165, 300, 200, 220]
    allres = json.load(open(OUT)) if os.path.exists(OUT) else {}
    for m in ms:
        r = analyse_field(m)
        print(json.dumps({k: v for k, v in r.items() if k != "lattices"}), flush=True)
        allres[str(m)] = r
        json.dump(allres, open(OUT, "w"), indent=1)


if __name__ == "__main__":
    main()
