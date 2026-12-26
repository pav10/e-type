#!/usr/bin/env python3
"""Non-modular ideal lattices: sample L = (J, Tr(a x conj y)) over Q(zeta_m) with NO condition on the determinant.

Witness condition: min(L) * min(L*) >= n (n = phi(m)).  It is invariant under scaling, so nothing is assumed about det.
  a = sum of NT terms |b|^2, b a random element of Z[zeta] with NC nonzero coefficients in {-1, 1}  (totally positive;
      NT = 1 is a norm, i.e. the lattice is isometric to (bJ, Tr(x conj y)); NT >= 2 is generic);
  J = O, or (l, zeta - r) for a prime l = 1 mod m, or a product of two such primes.
For each lattice the exact Gram matrix G and D * G^-1 (D = denominator) are reduced (LLL + BKZ-BLOCK); the vectors found
give exact upper bounds  min(L) <= u,  min(L*) <= w / D,  hence  min(L) min(L*) / n <= rho = u w / (D n).
rho < 1 excludes the lattice rigorously (the vectors are checked by bkz_vectors); rho >= 1 would only mean NOT KILLED.

Usage: python3 scripts/nonmod_ideal_sample.py M COUNT [BLOCK] [SEED]    (appends to results/nonmod_ideal_sample.json)
"""
import sys, os, json, time, random
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from r92_common import pari, bkz_vectors
OUT = os.path.join(HERE, "..", "results", "nonmod_ideal_sample.json")
m = int(sys.argv[1]); COUNT = int(sys.argv[2]); BLOCK = int(sys.argv[3]) if len(sys.argv) > 3 else 20
seed = int(sys.argv[4]) if len(sys.argv) > 4 else 1
rnd = random.Random(1000 * m + seed); t0 = time.time()
pari.allocatemem(1500000000, silent=True)
pari("m = %d; Phi = polcyclo(m); n = poldegree(Phi)" % m); n = int(pari("n"))
pari("gram0(aK) = { my(t = vector(n, k, trace(aK * Mod(x, Phi)^(k - 1)))); matrix(n, n, i, j, t[abs(i - j) + 1]) }")
pari("basisQ(l, r) = { my(B = matid(n)); B[1, 1] = l; for(i = 2, n, B[i, 1] = -lift(Mod(r, l)^(i - 1))); B }")
pari("cj(e) = subst(lift(e), x, Mod(x, Phi)^(m - 1))")
primes = []; l = 1
while len(primes) < 6:
    l += m
    if pari.isprime(l): primes.append((l, int(pari("lift(znprimroot(%d)^((%d - 1) / m))" % (l, l)))))


def ints(M): return [[int(c) for c in row] for row in pari("Vec(%s~)" % M)]


recs = []
for it in range(COUNT):
    nt = 0 if it == 0 else rnd.choice([1, 2, 2, 3]); nc = rnd.choice([2, 3, 4])
    if nt == 0: pari("a = Mod(1, Phi)"); adesc = "1"
    else:
        terms = []
        for _ in range(nt):
            terms.append(" + ".join("(%d)*x^%d" % (rnd.choice([-1, 1]), e) for e in rnd.sample(range(n), nc)))
        pari("a = Mod(0, Phi)")
        for t in terms: pari("b = Mod(%s, Phi); a = a + b * cj(b)" % t)
        adesc = " ; ".join(terms)
    k = 0 if it < 2 else rnd.choice([0, 1, 1, 2]); js = rnd.sample(primes, k)
    pari("BB = matid(n)")
    # J = intersection of the prime ideals: rows of the HNF basis of the kernel lattice of x -> (x mod Q_i)_i
    if js:
        L_ = 1
        for (l, r) in js: L_ *= l
        rr = int(pari("lift(chinese([%s]))" % ", ".join("Mod(%d, %d)" % (r, l) for (l, r) in js)))
        pari("BB = basisQ(%d, %d)" % (L_, rr))                             # (L, zeta - rr) = product of the coprime primes
    pari("G = BB * gram0(a) * BB~"); assert pari("G == G~ && denominator(G) == 1")
    pari("Gi = G^-1; D = denominator(Gi); H = D * Gi"); D = int(pari("D"))
    u = bkz_vectors(ints("G"), block=BLOCK, loops=4)[0][0]; w = bkz_vectors(ints("H"), block=BLOCK, loops=4)[0][0]
    rho = u * w / (D * n)
    recs.append(dict(a=adesc, J=[l for (l, r) in js], min_upper=u, dual_min_upper="%d/%d" % (w, D), rho=round(rho, 4)))
    print("m=%d n=%d #%d J=%s nt=%d: min<=%d, dual min<=%d/%d, rho<=%.4f  (%.0f s)" % (m, n, it, [l for (l, r) in js], nt, u, w, D, rho, time.time() - t0), flush=True)
data = json.load(open(OUT)) if os.path.exists(OUT) else {}
data.setdefault(str(m), []).append(dict(m=m, n=n, block=BLOCK, seed=seed, max_rho=max(r["rho"] for r in recs), records=recs))
json.dump(data, open(OUT, "w"), indent=1)
print("m=%d n=%d: %d lattices, max rho %.4f (witness needs rho >= 1)" % (m, n, len(recs), max(r["rho"] for r in recs)), flush=True)
