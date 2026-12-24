#!/usr/bin/env python3
"""MW128: numerical checks behind the bootstrap bound of PLAN 8.19.
(a) (tau_b - 1) L_5 is contained in pi L_4 for the 12 generating translations (L_5 = 4L*, L_4 = L cap pi^3 L*);
(b) all norms on L_4 are divisible by 8, and min-related congruences on L_3;
(c) Sum over the 4096 translation lifts of <tau_b v, v>^2 = 32 |v|^4 is implied by the extraspecial structure
    (results/mw128_shift_group.json); here: the number of b with tau_b^2 = +1.
Usage: mw128_bootstrap_check.py mats.json"""
import sys, os, json
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
import cypari2
pari = cypari2.Pari(); pari.allocatemem(4 * 10 ** 9)
mats = json.load(open(sys.argv[1]))
pari("G = %s; Gi = G^-1" % json.load(open(R + "/results/mw128_gram.json"))["G"])
pari("PHI = %s" % json.load(open(R + "/results/mw128_gens.json"))["phi"])
pari("TS = [%s]" % ", ".join(mats))
# x in pi L_4  <=>  PHI^-1 x integral and G PHI^-4 x integral
ok = all(int(pari("my(X = (TS[%d] - matid(128)) * 4 * Gi); denominator(PHI^-1 * X) == 1 && denominator(G * PHI^-4 * X) == 1" % i)) for i in range(1, 13))
print("(a) (tau_b - 1) L_5 in pi L_4 for all 12 generators:", ok)
pari("Lj(k) = { my(A = G * PHI^(-k), MM, dd); MM = matconcat([matid(128), mattranspose(A)]); dd = denominator(MM); mattranspose(mathnf(MM * dd) / dd)^-1 }")
for j, m in ((4, 8), (3, 4)):
    pari("B = Lj(%d); Gj = mattranspose(B) * G * B" % (j - 1))
    okd = int(pari("vecmin(vector(128, i, Gj[i, i] %% %d == 0))" % m)); oko = int(pari("denominator(Gj / %d) == 1" % (m // 2)))
    print("(b) L_%d: all norms divisible by %d:" % (j, m), bool(okd and oko), " index 2^%d" % int(pari("valuation(matdet(B), 2)")))
# (c) count singular b: tau_b^2 = +1, via the quadratic form on F_2^12 determined by squares and commutators of the generators
sg = json.load(open(R + "/results/mw128_shift_group.json")); sq = [s == "-1" for s in sg["square"]]; cm = [[c == "-1" for c in r] for r in sg["commutator"]]
ns = 0
for b in range(4096):
    q = 0
    for i in range(12):
        if b >> i & 1:
            q ^= sq[i]
            for j in range(i + 1, 12):
                if b >> j & 1: q ^= cm[i][j]
    ns += (q == 0)
print("(c) translations with square +1 (including the identity):", ns)
