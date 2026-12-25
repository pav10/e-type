#!/usr/bin/env python3
"""The irreducible 92-dimensional rational representations of PSL2(47) (PLAN 8.35):
  s2 : theta_3 + theta_9  (character field F = Q(sqrt 2)),   s3 : theta_2 + theta_10  (F = Q(sqrt 3)),
cut out of the monomial representation Ind_{D48}^G(lambda) of degree 1081 (gap/r92_induce.g), which contains every
cuspidal character once, as the kernel of K^2 - c, K = class sum of an element r of order 24 (central in QG; on theta_k it
is the scalar 47 theta_k(r) = -94 cos(pi k / 12)), c = 2 * 47^2 (s2) or 3 * 47^2 (s3).
L0 = V cap Z^1081 is G-invariant; s = K / 47 restricted to V is sqrt(c) / 47 = sqrt 2 or sqrt 3 (up to sign) and lies in
End_G(V); L = L0 + s L0 is an O_F-lattice.  The form is the restriction of the standard form (invariant: monomial).
Output <SCR>/<name>.json: gens (column convention, L-coordinates), G (Gram of the standard form), s (matrix of sqrt d).
usage: r92_irr_build.py s2|s3"""
import sys, os, json, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r92_common import pari, SCR, setmat, getmat
name = sys.argv[1]; d = {"s2": 2, "s3": 3}[name]; t0 = time.time()
J = json.load(open(SCR + "/ind1081.json")); N = len(J["gens"][0])
def mono(g):
    A = np.zeros((N, N), dtype=np.int64)
    for i, (j, e) in enumerate(g): A[j - 1, i] = e
    return A
gens = [mono(g) for g in J["gens"]]
K = np.zeros((N, N), dtype=np.int64)
for i, j, v in J["csum1"]: K[j - 1, i - 1] += v
for A in gens: assert (A @ K == K @ A).all(), "class sum not central"
c = d * 47 ** 2
M = K @ K - c * np.eye(N, dtype=np.int64)
print("matrices ready (%.0fs)" % (time.time() - t0), flush=True)
setmat("Mk", M.tolist())
pari("Ke = matker(Mk)"); dim = int(pari("#Ke"))
print("kernel dimension %d (%.0fs)" % (dim, time.time() - t0), flush=True)
assert dim == 92
pari("Ke = matrixqz(Ke, -2)")          # Z-basis of V cap Z^N
setmat("Ksum", K.tolist())
for k, A in enumerate(gens): setmat("A%d" % k, A.tolist())
pari("P = matsolve(Ke~ * Ke, Ke~)")   # left inverse on V
pari("g1 = P * A0 * Ke; g2 = P * A1 * Ke; sq = P * Ksum * Ke / 47")
assert pari("A0 * Ke == Ke * g1 && A1 * Ke == Ke * g2 && Ksum * Ke == 47 * Ke * sq"), "V not invariant"
assert pari("denominator(g1) == 1 && denominator(g2) == 1"), "L0 not invariant"
assert pari("sq^2 == %d" % d)
pari("Gf = Ke~ * Ke")
# O_F-closure L = L0 + sq L0
pari("C = hnfq(matconcat([matid(92), sq]))")
print("[L0 + sqrt(d) L0 : L0] =", pari("1/matdet(C)"), flush=True)
pari("Ci = C^-1; g1 = Ci * g1 * C; g2 = Ci * g2 * C; sq = Ci * sq * C; Gf = C~ * Gf * C")
pari("U = qflllgram(Gf, 1); Ui = U^-1; g1 = Ui * g1 * U; g2 = Ui * g2 * U; sq = Ui * sq * U; Gf = U~ * Gf * U")
assert pari("denominator(g1) == 1 && denominator(g2) == 1 && denominator(sq) == 1")
assert pari("g1~ * Gf * g1 == Gf && g2~ * Gf * g2 == Gf && sq~ * Gf == Gf * sq")
pari("cG = content(Gf); Gf = Gf / cG")
print("form: content removed %s, det %s, min diag %s" % (pari("cG"), pari("factor(matdet(Gf))"), pari("vecmin(vector(92, i, Gf[i,i]))")), flush=True)
json.dump({"gens": [getmat("g1"), getmat("g2")], "G": getmat("Gf"), "s": getmat("sq"), "d": d},
          open(SCR + "/%s.json" % name, "w"))
print("written %s/%s.json (%.0fs)" % (SCR, name, time.time() - t0))
