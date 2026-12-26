#!/usr/bin/env python3
"""(r84g: copy of scripts/r80g_theta40.py for SL2(43).)  The rank-84 lattice of 2 theta_11 (theta_11 the faithful rational
cuspidal character of degree 42, Schur index 2) cut out of Ind_{C22}(lambda) (gap/r84g_induce43c.g, <SCR>/ind3612.json) as
the eigenspace 86 of the class sum of r^2.  Output <SCR>/c43.json: gens (column convention), G (invariant form, content removed).
usage: R92_SCRATCH=<SCR> python3 scripts/r84g_theta42.py"""
import sys, os, json, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
os.environ.setdefault("R92_SCRATCH", "/tmp/claude-0/s/163932664219/scratchpad/agentT/c43")
from r92_common import pari, SCR, setmat, getmat
t0 = time.time()
J = json.load(open(SCR + "/ind3612.json")); N = len(J["gens"][0])
def mono(g):
    A = np.zeros((N, N), dtype=np.int64)
    for i, (j, e) in enumerate(g): A[j - 1, i] = e
    return A
gens = [mono(g) for g in J["gens"]]
M = np.zeros((N, N), dtype=np.int64)
for i, j, v in J["csum2"]: M[j - 1, i - 1] += v
for A in gens: assert (A @ M == M @ A).all()
ev, dim = 86, 84
Mk = M - ev * np.eye(N, dtype=np.int64)
# kernel: first mod a prime to find 84 pivot-free columns, then solve exactly on a square subsystem (cheap), verify exactly
setmat("Mk", Mk.tolist()); print("matrix loaded (%.0fs)" % (time.time() - t0), flush=True)
pari("Ke = matkerint(Mk)") if False else pari("Ke = matrixqz(matker(Mk), -2)")
d = int(pari("#Ke")); print("eigenspace dimension", d, "(%.0fs)" % (time.time() - t0), flush=True); assert d == dim
assert pari("Mk * Ke == 0")
for k, A in enumerate(gens): setmat("A%d" % k, A.tolist())
pari("P = matsolve(Ke~ * Ke, Ke~); g1 = P * A0 * Ke; g2 = P * A1 * Ke")
assert pari("A0 * Ke == Ke * g1 && A1 * Ke == Ke * g2 && denominator(g1) == 1 && denominator(g2) == 1")
pari("Gf = Ke~ * Ke; U = qflllgram(Gf, 1); Ui = U^-1; g1 = Ui * g1 * U; g2 = Ui * g2 * U; Gf = U~ * Gf * U; Gf /= content(Gf)")
assert pari("g1~ * Gf * g1 == Gf && g2~ * Gf * g2 == Gf")
print("det", pari("factor(matdet(Gf))"), " min diag", pari("vecmin(vector(#Gf, i, Gf[i,i]))"), flush=True)
json.dump({"gens": [getmat("g1"), getmat("g2")], "G": getmat("Gf")}, open(SCR + "/c43.json", "w"))
print("written (%.0fs)" % (time.time() - t0))
