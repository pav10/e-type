#!/usr/bin/env python3
"""(r80g: copy of scripts/r92_theta46.py for PSL2(41): theta_7 (rank 40, rational, theta_7(r) = 1, r of order 21) cut out of
Ind_{D42}(sign) (gap/r80g_induce41.g, file <SCR>/ind820.json) as the eigenspace K1 = 41.  usage: r80g_theta40.py th7 | c41 (c41: SL2(41), faithful theta_7 of degree 40, Schur index 2, rank 80, from Ind_{C42}(lambda), gap/r80g_induce41c.g, file ind1640.json, eigenvalue -41))
Rank-46 PSL2(47)-lattices in the rational 46-dimensional representations (PLAN 8.35):
  th4, th6, th8 : the rational cuspidal characters theta_k (k = 4, 6, 8; theta_k(r^m) = -2 cos(2 pi k m / 24), r of order 24),
  psi           : 23 + 23' (character field Q(sqrt -47), End_G = Q(sqrt -47)).
Cut out of Ind_{D48}^G(lambda) (gap/r92_induce.g) as eigenspaces of the class sums K1 (of r) and K2 (of r^2), which act
on chi by 2162 chi(r^m) / chi(1):
  th4: K1 = -47,  th8: K1 = +47,  th6: K2 = +94,  psi: K1 = +94   (each eigenvalue occurs for that constituent only).
Output <SCR>/<name>.json : gens (column convention), G (restriction of the standard form, content removed).
usage: r92_theta46.py th4|th6|th8|psi"""
import sys, os, json, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r92_common import pari, SCR, setmat, getmat
name = sys.argv[1]; t0 = time.time()
J = json.load(open(SCR + ("/ind1640.json" if name == "c41" else "/ind820.json"))); N = len(J["gens"][0])
def mono(g):
    A = np.zeros((N, N), dtype=np.int64)
    for i, (j, e) in enumerate(g): A[j - 1, i] = e
    return A
gens = [mono(g) for g in J["gens"]]
K = {}
for key in [k for k in ("csum1", "csum7") if k in J]:
    M = np.zeros((N, N), dtype=np.int64)
    for i, j, v in J[key]: M[j - 1, i - 1] += v
    for A in gens: assert (A @ M == M @ A).all()
    K[key] = M
which, ev, dim = {"th7": ("csum1", 41, 40), "c41": ("csum1", -41, 80)}[name]
setmat("Mk", (K[which] - ev * np.eye(N, dtype=np.int64)).tolist())
pari("Ke = matrixqz(matker(Mk), -2)"); d = int(pari("#Ke")); print("eigenspace dimension", d, flush=True); assert d == dim
for k, A in enumerate(gens): setmat("A%d" % k, A.tolist())
pari("P = matsolve(Ke~ * Ke, Ke~); g1 = P * A0 * Ke; g2 = P * A1 * Ke")
assert pari("A0 * Ke == Ke * g1 && A1 * Ke == Ke * g2 && denominator(g1) == 1 && denominator(g2) == 1")
pari("Gf = Ke~ * Ke; U = qflllgram(Gf, 1); Ui = U^-1; g1 = Ui * g1 * U; g2 = Ui * g2 * U; Gf = U~ * Gf * U; Gf /= content(Gf)")
assert pari("g1~ * Gf * g1 == Gf && g2~ * Gf * g2 == Gf")
print("det", pari("factor(matdet(Gf))"), " min diag", pari("vecmin(vector(#Gf, i, Gf[i,i]))"), flush=True)
json.dump({"gens": [getmat("g1"), getmat("g2")], "G": getmat("Gf")}, open(SCR + "/%s.json" % name, "w"))
print("written (%.0fs)" % (time.time() - t0))
