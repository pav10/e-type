#!/usr/bin/env python3
"""Rank 84: explicit 3-elementary ideal lattices (J, Tr(a x conj y)) of determinant 3^(phi(m)/2) over Q(zeta_m).

Numerical confirmation of results/aut_types84.md section 7 (Proposition 1: the genus a J conj(J) D = A is non-empty, with
A = (sqrt(-3)) for 3 | m and A = a prime over 3 otherwise) and a small SAMPLE of classes; NOT an enumeration of the genus.
Everything is done in K+ (degree phi(m)/2, bnfinit GRH-conditional; the lattices produced are verified exactly, so the
existence statements do not depend on GRH):
  b = A+ D_{K+}^-1;  J = O or J = Q = (l, zeta - r) a prime of degree 1 (l = 1 mod m), N(J) = q+ = (l, t - r - 1/r);
  need a >> 0 with (a) = b N(J)^-1: bnfisprincipal, then the signs are corrected by a unit (F_2-linear algebra on bnfsignunit);
  further forms: a * u, u running over the totally positive units modulo squares (this counts every Hermitian class twice
  when N(eps), eps = a unit with eps/conj(eps) not in mu^2, is not a square; harmless for a sample).
For each lattice: Gram matrix (exact), checks (integral, even, det = 3^(phi/2), 3 G^-1 integral), LLL + BKZ: the smallest
norm found is an exact upper bound for the minimum.  m = 21 is the control: the result must be the Coxeter-Todd lattice
(minimum 4, checked with qfminim).

A lattice with no vector of norm < 16 found after BKZ-BLOCK is reduced again with the block sizes DEEP (default 40,50);
if it still survives its Gram matrix is stored (it is then only NOT KILLED: BKZ proves no lower bound).

Usage: python3 scripts/r84_ideal_sample.py M NPRIMES [BLOCK] [DEEP]     (appends to results/r84_ideal_sample.json)
"""
import sys, os, json, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from r92_common import pari, bkz_vectors
OUT = os.path.join(HERE, "..", "results", "r84_ideal_sample.json")

m = int(sys.argv[1]); NPR = int(sys.argv[2]); BLOCK = int(sys.argv[3]) if len(sys.argv) > 3 else 20
DEEP = [int(b) for b in sys.argv[4].split(",")] if len(sys.argv) > 4 else [40, 50]
TARGET = 16                                                # minimum of the extremal 3-modular lattice of rank 84
t0 = time.time()
pari("m = %d; Phi = polcyclo(m); n = poldegree(Phi); d = n / 2" % m)
n = int(pari("n")); d = n // 2
pari("g = minpoly(Mod(x + x^(m-1), Phi)); R = polredbest(g, 1); P = R[1]; troot = R[2]; rev = modreverse(troot)")
pari("Kp = bnfinit(P, 1)")
print("m = %d: bnfinit(K+) degree %d in %.1f s; class group %s" % (m, d, time.time() - t0, pari("Kp.cyc")), flush=True)
# element of K+ (t_POLMOD mod P) -> t_POLMOD mod Phi
pari("toK(e) = subst(lift(subst(lift(e), x, rev)), x, Mod(x + x^(m-1), Phi))")
pari("S = bnfsignunit(Kp); S = matconcat([vectorv(d, i, -1), S]); S2 = apply(t -> (1 - t) / 2, S)")
pari("fu = concat([Mod(-1, P)], Kp.fu); S2m = Mod(S2, 2); Ker = lift(matker(S2m))")
sgnrank = int(pari("matrank(S2m)")); nker = int(pari("#Ker"))
# kernel of the sign map on U+/U+^2: totally positive units modulo squares
print("sign rank %d of %d; [U+_(>>0) : U+^2] = 2^%d" % (sgnrank, d, d - sgnrank), flush=True)
assert nker == d - sgnrank
pr3 = pari("pr3 = idealprimedec(Kp, 3)")
info3 = [(int(pari("pr3[%d].e" % (i + 1))), int(pari("pr3[%d].f" % (i + 1)))) for i in range(len(pr3))]
print("primes of K+ over 3 (e, f):", info3, flush=True)
if m % 3 == 0: assert info3 == [(2, d // 2)]
else: assert info3 == [(1, d // 2)] * 2
pari("bid = idealmul(Kp, pr3[1], idealinv(Kp, Kp.diff))")
pari("""form(c) = { my(r = bnfisprincipal(Kp, c), a, sg, sol, u);
   if(r[1] != 0, return(0));
   a = nfbasistoalg(Kp, r[2]); sg = nfeltsign(Kp, a);
   sol = matinverseimage(S2m, Mod(vectorv(d, i, (1 - sg[i]) / 2), 2));
   if(#sol == 0, return(0));
   sol = lift(sol); u = prod(i = 1, #fu, fu[i]^sol[i]);
   a * u }""".replace("\n", " "))
pari("""gram0(aK) = { my(t = vector(n, k, trace(aK * Mod(x, Phi)^(k - 1)))); matrix(n, n, i, j, t[abs(i - j) + 1]) }""")
pari("""basisQ(l, r) = { my(B = matid(n)); B[1, 1] = l; for(i = 2, n, B[i, 1] = -lift(Mod(r, l)^(i - 1))); B }""")   # rows: l, zeta^i - r^i


def lattices(label, cexpr, Bexpr):
    res = []
    a = pari("a0 = form(%s)" % cexpr)
    if pari("a0 == 0"):
        print("  %s: no totally positive generator (class without a form)" % label, flush=True)
        return [dict(J=label, form=False)]
    for mask in range(2 ** nker):
        pari("a1 = a0")
        for j in range(nker):
            if mask >> j & 1: pari("a1 = a1 * prod(i = 1, #fu, fu[i]^Ker[i, %d])" % (j + 1))
        pari("G0 = gram0(toK(a1))")
        assert all(int(s) == 1 for s in pari("nfeltsign(Kp, a1)"))
        if Bexpr: pari("BB = %s; G = BB * G0 * BB~" % Bexpr)
        else: pari("G = G0")
        assert pari("denominator(G) == 1") and pari("G == G~")
        even = all(int(pari("G[%d,%d]" % (i, i))) % 2 == 0 for i in range(1, n + 1))
        det = pari("matdet(G)"); ok3 = bool(pari("denominator(3 * G^-1) == 1"))
        assert det == 3 ** d and even and ok3, (label, mask, even, ok3)
        G = [[int(c) for c in row] for row in pari("Vec(G~)")]
        bits = max(abs(c) for row in G for c in row).bit_length()
        vec = bkz_vectors(G, block=BLOCK, loops=4)
        mn = vec[0][0]; stages = [[BLOCK, mn]]
        for blk in DEEP:                                   # stronger reduction while no vector of norm < TARGET is known
            if mn < TARGET or n <= 16: break
            vec = bkz_vectors(G, block=blk, loops=8); mn = min(mn, vec[0][0]); stages.append([blk, vec[0][0]])
        rec = dict(J=label, form=True, unit_mask=mask, det="3^%d" % d, even=True, three_elementary=True, entry_bits=bits, min_upper=mn, bkz_stages=stages)
        if mn >= TARGET: rec["gram"] = G
        if n <= 16:
            pari("mv = qfminim(G)"); rec["min_exact"] = int(pari("mv[2]")); rec["kissing"] = int(pari("mv[1]"))
        print("  %s unit %d: even, det 3^%d, 3L# < L verified; entries up to %d bits; min <= %d %s%s  (%.0f s)" % (
            label, mask, d, bits, mn, stages, " (exact min %s, kissing %s)" % (rec.get("min_exact"), rec.get("kissing")) if n <= 16 else "", time.time() - t0), flush=True)
        res.append(rec)
    return res


allres = lattices("O", "bid", None)
l = 1; cnt = 0
while cnt < NPR:
    l += m
    if not pari.isprime(l): continue
    cnt += 1
    r = int(pari("lift(znprimroot(%d)^((%d - 1) / m))" % (l, l)))
    pari("qp = idealadd(Kp, %d, troot - lift(Mod(%d, %d) + 1 / Mod(%d, %d)))" % (l, r, l, r, l))
    assert int(pari("idealnorm(Kp, qp)")) == l
    allres += lattices("(%d, zeta - %d)" % (l, r), "idealmul(Kp, bid, idealinv(Kp, qp))", "basisQ(%d, %d)" % (l, r))
data = json.load(open(OUT)) if os.path.exists(OUT) else {}
good = [x for x in allres if x.get("form")]
data[str(m)] = dict(m=m, degree=n, h_plus=str(pari("Kp.no")), sign_rank=sgnrank, tp_units_mod_squares=2 ** nker, primes_over_3_in_Kplus=info3,
                    block=BLOCK, classes_tried=len(set(x["J"] for x in allres)), classes_with_form=len(set(x["J"] for x in good)),
                    lattices=len(good), min_upper_bounds=sorted(x["min_upper"] for x in good), records=allres, seconds=round(time.time() - t0, 1))
json.dump(data, open(OUT, "w"), indent=1)
print("m = %d: %d lattices, all even, det 3^%d, 3-elementary (verified exactly); upper bounds for the minimum: %s" % (
    m, len(good), d, sorted(x["min_upper"] for x in good)), flush=True)
