#!/usr/bin/env python3
"""MW128: the 64-dimensional sublattice of L* on which a translation tau acts as sign (argv[3] = 1 or -1):
is there a vector of norm < 6?  BKZ (fpylll, on a scaled floating Cholesky basis) is used only to find a good
unimodular transformation; the decision is then made exactly by PARI qfminim on the transformed integral Gram.
Usage: mw128_fixed64.py mats.json bitmask sign [bkz_block] -> results/mw128_fixed64_<bitmask>_<sign>.json"""
import sys, os, json, time
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
import cypari2
from fpylll import IntegerMatrix, LLL, BKZ
pari = cypari2.Pari(); pari.allocatemem(4 * 10 ** 9)
mats = json.load(open(sys.argv[1])); bits = int(sys.argv[2]); sign = int(sys.argv[3]); blk = int(sys.argv[4]) if len(sys.argv) > 4 else 40
pari("G = %s; Gi = G^-1" % json.load(open(R + "/results/mw128_gram.json"))["G"])
pari("TS = [%s]" % ", ".join(mats))
pari("M = %s; M = G * M * Gi" % "*".join("TS[%d]" % (i + 1) for i in range(12) if bits >> i & 1))
assert int(pari("M^2 == matid(128)"))
pari("K = matkerint(M - (%d) * matid(128)); Gf = mattranspose(K) * Gi * K; Dg = denominator(Gf); Gz = Gf * Dg; Ul = qflllgram(Gz); Gz = mattranspose(Ul) * Gz * Ul" % sign)
d = int(pari("#K")); dg = int(pari("Dg")); print("dim", d, "denominator", dg, "log2 det (L* scale) %.2f" % float(pari("log(matdet(Gz) / Dg^%d) / log(2)" % d)), flush=True)
pari.set_real_precision(60)
C = pari("round(qfcholesky(Gz) * 10^12)")                        # Gz ~ C~ * C / 10^24 ; columns of C = basis vectors
A = IntegerMatrix.from_matrix([[int(C[j][i]) for i in range(d)] for j in range(d)])      # rows = basis vectors
U = IntegerMatrix.identity(d); t0 = time.time()
LLL.reduction(A, U)
for b in (20, 30, blk):
    BKZ.reduction(A, BKZ.Param(b, max_loops=8, flags=BKZ.MAX_LOOPS), U=U) if False else None
from fpylll import GSO
Mg = GSO.Mat(A, U=U); Mg.update_gso(); L = LLL.Reduction(Mg); L()
from fpylll.algorithms.bkz2 import BKZReduction
bk = BKZReduction(Mg)
for b in (20, 30, blk): bk(BKZ.Param(b, max_loops=6, flags=BKZ.MAX_LOOPS)); print("BKZ-%d done %.0fs, first norm %.3f" % (b, time.time() - t0, sum(x * x for x in A[0]) / 1e24 / dg), flush=True)
pari("Ub = %s~" % str([[int(U[i, j]) for j in range(d)] for i in range(d)]).replace("[[", "[").replace("]]", "]").replace("], [", "; "))
assert abs(int(pari("matdet(Ub)"))) == 1
pari("Gb = mattranspose(Ub) * Gz * Ub"); print("exact first norms after BKZ:", sorted(int(pari("Gb[%d,%d]" % (i, i))) / dg for i in range(1, d + 1))[:5], flush=True)
t0 = time.time(); v = pari("qfminim(Gb, 6 * Dg - 1, 4)")
res = {"bitmask": bits, "sign": sign, "dim": d, "vectors_of_norm_below_6 (up to sign, capped)": int(v[0]) // 2, "largest": (int(v[1]) / dg if int(v[0]) else None)}
if int(v[0]): res["example_in_Lstar_coordinates"] = [int(x) for x in pari("K * Ul * Ub * %s[, 1]" % "qfminim(Gb, 6 * Dg - 1, 4)[3]")]; res["example_norm"] = float(pari("my(w = K * Ul * Ub * qfminim(Gb, 6 * Dg - 1, 4)[3][, 1]); w~ * Gi * w"))
print(res, "%.0fs" % (time.time() - t0), flush=True)
json.dump(res, open(R + "/results/mw128_fixed64_%d_%d.json" % (bits, sign), "w"), indent=1)
