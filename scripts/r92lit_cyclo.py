#!/usr/bin/env python3
"""Screen of cyclotomic ideal lattices of degree 92:  L_a = (Z[zeta_m], Tr(a x conj y)),  phi(m) = 92.

For a totally positive a in K^+ (more generally any positive weight vector alpha_k = sigma_k(a), alpha_k = alpha_{-k})
the Gram matrix in the power basis is G_a[i,j] = sum_k alpha_k zeta_k^(i-j), and L_a^* has Gram G_a^{-1} in the
dual basis.  Upper bounds for min L_a and min L_a^* come from explicit vectors (LLL), so every printed product is
an upper bound for that a.

1. list of m with phi(m) = 92 (complete: phi(m) >= sqrt(m/2), so m <= 2*92^2);
2. a = 1, exact rational arithmetic: explicit vectors x in O, z in D^{-1} with Tr(x x^bar) Tr(z z^bar) = P1;
3. neighbourhood bound (own proof): if |log alpha_k - mean| <= rho for all k then
       min L_a * min L_a^* <= e^{2 rho} * P1,  so the product is < 92 for rho < rho0 = log(92/P1)/2;
4. heuristic: random log-normal weights, LLL upper bounds (not a proof for all a).
usage: r92lit_cyclo.py [samples per sigma] [comma-separated sigmas]
"""
import sys, math, random
import cypari2
pari = cypari2.Pari(); pari.allocatemem(2 * 10 ** 9); pari.set_real_precision(60)

def bkz_min(name, bs=20):
    """upper bound for the minimum of the real Gram matrix `name` (exact vector, norm re-evaluated in PARI)."""
    from fpylll import IntegerMatrix, LLL, BKZ, GSO
    from fpylll.algorithms.bkz2 import BKZReduction
    pari("Cq = qfgaussred(%s); Bq = matrix(92, 92, i, j, sqrt(Cq[i,i]) * if (i == j, 1, if (i < j, Cq[i,j], 0)))" % name)
    pari("sc = 2^150 / sqrt(vecmax(vector(92, i, %s[i,i])))" % name)
    Bm = [[int(pari("round(Bq[%d,%d] * sc)" % (i + 1, j + 1))) for i in range(92)] for j in range(92)]
    A = IntegerMatrix.from_matrix(Bm); U = IntegerMatrix.identity(92)
    from fpylll import FPLLL; FPLLL.set_precision(240)
    M = GSO.Mat(A, U=U, float_type="mpfr"); M.update_gso(); LLL.Reduction(M)()
    BKZReduction(M)(BKZ.Param(block_size=bs, max_loops=4, flags=BKZ.AUTO_ABORT | BKZ.MAX_LOOPS))
    best = None
    for i in range(92):
        u = [int(U[i][j]) for j in range(92)]
        v = float(pari("(%s) * %s * (%s)~" % (u, name, u)))
        best = v if best is None else min(best, v)
    return best

def main():
    ns = int(sys.argv[1]) if len(sys.argv) > 1 else 20
    ms = [m for m in range(1, 2 * 92 ** 2 + 1) if int(pari("eulerphi(%d)" % m)) == 92]
    print("m with phi(m) = 92:", ms)
    fields = sorted(set(m if m % 2 else (m // 2 if (m // 2) % 2 else m) for m in ms))
    print("distinct fields Q(zeta_m), m =", fields)
    rng = random.Random(1)
    out = {}
    for m in fields:
        n = 92
        ks = [k for k in range(1, m) if math.gcd(k, m) == 1]
        # exact Gram for a = 1: Tr(zeta^d) = Ramanujan sum c_m(d)
        pari("rs(d) = my(g = gcd(d, %d)); moebius(%d / g) * eulerphi(%d) / eulerphi(%d / g)" % (m, m, m, m))
        pari("G1 = matrix(92, 92, i, j, rs(i - j))")
        pari("U = qflllgram(G1, 1); A = mattranspose(U) * G1 * U; m1 = vecmin(vector(92, i, A[i, i]))")
        pari("Gd = G1^-1; U2 = qflllgram(Gd, 1); A2 = mattranspose(U2) * Gd * U2; m2 = vecmin(vector(92, i, A2[i, i]))")
        m1 = pari("m1"); m2 = pari("m2"); P1 = float(pari("m1 * m2"))
        rho0 = 0.5 * math.log(92 / P1)
        print("\nm = %d: a = 1: min L_1 <= %s, min L_1^* <= %s, product <= %s = %.4f;  det L_1 = %s" %
              (m, m1, m2, pari("m1 * m2"), P1, pari("factor(matdet(G1))")), flush=True)
        print("   neighbourhood bound: product < 92 whenever |log alpha_k - mean| <= rho0 = %.3f (factor e^rho0 = %.2f)" % (rho0, math.exp(rho0)))
        # heuristic sampling
        pari("zs = vector(%d, k, exp(2 * Pi * I * %s[k] / %d))" % (len(ks), ks, m))
        best = {}
        for sig in ([0.25, 0.5, 1.0, 2.0, 3.0] if len(sys.argv) < 3 else [float(v) for v in sys.argv[2].split(",")]):
            worst = 0.0
            for _ in range(ns):
                half = {}
                al = []
                for k in ks:
                    kk = min(k, m - k)
                    if kk not in half: half[kk] = math.exp(sig * rng.gauss(0, 1))
                    al.append(half[kk])
                pari("al = [%s]" % ",".join("%.20g" % x for x in al))
                pari("Ga = real(matrix(92, 92, i, j, sum(k = 1, 92, al[k] * zs[k]^(i - j))))")
                pari("Ua = qflllgram(Ga, 1); Ba = mattranspose(Ua) * Ga * Ua; u1 = vecmin(vector(92, i, Ba[i, i]))")
                pari("Gi = Ga^-1; Ub = qflllgram(Gi, 1); Bb = mattranspose(Ub) * Gi * Ub; u2 = vecmin(vector(92, i, Bb[i, i]))")
                pr = float(pari("u1 * u2"))
                if pr > 10:      # LLL is weak on skewed forms: refine both sides with BKZ-20
                    pr = min(float(pari("u1")), bkz_min("Ba")) * min(float(pari("u2")), bkz_min("Bb"))
                worst = max(worst, pr)
            best[sig] = worst
            print("   sigma = %.2f: largest LLL upper bound for the product over %d random weights: %.3f" % (sig, ns, worst), flush=True)
        out[m] = (P1, rho0, best)
    return out

if __name__ == "__main__":
    main()
