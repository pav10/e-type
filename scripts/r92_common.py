#!/usr/bin/env python3
"""Common machinery for the PSL2(47)-lattices of rank 92 (PLAN 8.35).

Convention: a representation is given by integer matrices acting on COLUMNS of a reference lattice L0 = Z^92;
lattices are given by basis matrices C (columns, L0-coordinates).  Gram matrices: Gram(C) = C~ * Gf * C.
  load(name)            loads <SCR>/<name>.json with keys gens (list of matrices), Gf (a positive invariant form)
  commutant(gens)       Q-basis of End_G(Q^92) (integral matrices), by spinning one vector:
                        X is determined by w = X e_1 via X (W_i e_1) = W_i w.
PARI functions (after setup): ghom(C1, C2) = Z-basis of {phi in End_G : phi C1 <= C2},  gorder(C) = ghom(C, C).
"""
import sys, os, json, time, random
import cypari2
pari = cypari2.Pari(); pari.allocatemem(4 * 10 ** 9)
pari.set_real_precision(60)
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
SCR = os.environ.get("R92_SCRATCH", "/tmp/claude-0/s/163932664219/scratchpad/agentJ")
os.makedirs(SCR, exist_ok=True)

def gp(M): return "[" + ";".join(",".join(str(c) for c in r) for r in M) + "]"
def setmat(name, M): pari("%s = %s" % (name, gp(M)))
def getmat(expr): return [[int(c) for c in r] for r in pari("Vec((%s)~)" % expr)]
def getmatq(expr): return [[str(c) for c in r] for r in pari("Vec((%s)~)" % expr)]
pari("hnfq(A) = my(d = denominator(A)); mathnf(d * A) / d")
pari("lint(A, B) = my(X = hnfq(matconcat([(A^-1)~, (B^-1)~]))); hnfq((X^-1)~)")

def commutant(ngens, n):
    """gens are in GP variables g1..g<ngens>; returns the dimension and defines Dq = vector of integral Q-basis matrices."""
    pari("n = %d" % n)
    # spin e_1
    pari("e1 = vectorv(n, i, i == 1); Wl = List([matid(n)]); Bs = Mat(e1); rk = 1")
    rng = random.Random(1); it = 0
    while int(pari("rk")) < n:
        it += 1; assert it < 50 * n
        j = rng.randrange(int(pari("#Wl"))); k = rng.randrange(1, ngens + 1)
        pari("Wn = g%d * Wl[%d]; v = Wn * e1; B2 = matconcat([Bs, v])" % (k, j + 1))
        if int(pari("matrank(B2)")) > int(pari("rk")): pari("Bs = B2; listput(Wl, Wn); rk++")
    pari("Bi = Bs^-1")
    # X_k = [W_i e_k]_i * Bi ;  conditions X g = g X
    pari("Xk = vector(n, k, matrix(n, n, a, i, Wl[i][a, k]) * Bi)")
    eqs = []
    rows = []
    pari("EQ = matconcat(vector(n, k, concat(vector(%d, s, concat(Vec(Xk[k] * g_[s] - g_[s] * Xk[k]))))))" % ngens)
    pari("K = matker(EQ)")
    d = int(pari("#K"))
    pari("Dq = vector(#K, j, my(X = sum(k = 1, n, K[k, j] * Xk[k])); X / content(X))")
    assert pari("vecmin(vector(#Dq, j, vecmin(vector(#g_, s, Dq[j] * g_[s] == g_[s] * Dq[j]))))")
    return d

def setup_gens(gens):
    for i, M in enumerate(gens): setmat("g%d" % (i + 1), M)
    pari("g_ = [" + ",".join("g%d" % (i + 1) for i in range(len(gens))) + "]")

pari("""ghom(C1, C2) = { my(Ci = C2^-1, A = matconcat(vector(#Dq, i, concat(Vec(Ci * Dq[i] * C1)))), U);
  U = matinverseimage(A, matrixqz(A * denominator(A), -2));
  vector(#Dq, j, sum(i = 1, #Dq, U[i, j] * Dq[i])); }""")
pari("gorder(C) = ghom(C, C)")

def bkz_vectors(G, block=24, loops=6, seed=0):
    """G: integer Gram matrix (list of lists).  LLL then BKZ (fpylll, block <= block, pruned if strategies exist).
    Returns the reduced basis as a list of (exact norm, coefficient vector in the INPUT basis), sorted by norm.
    Every norm is an upper bound for the minimum; nothing here is a proof of a lower bound."""
    import numpy as np
    from fpylll import IntegerMatrix, GSO, LLL, BKZ
    from fpylll.algorithms.bkz2 import BKZReduction
    _STRAT = os.path.join(R, "data", "fplll_default_strategies.json")
    n = len(G)
    setmat("Gb_", G)
    pari("U0_ = qflllgram(Gb_, 1); Gl_ = U0_~ * Gb_ * U0_")
    Gl = getmat("Gl_")
    Gn = np.array(Gl, dtype=np.float64)
    Rm = np.linalg.cholesky(Gn).T
    scale = 2.0 ** 40 / max(1.0, float(np.sqrt(Gn.diagonal().max())))
    A = IntegerMatrix.from_matrix([[int(round(scale * Rm[i, j])) for i in range(n)] for j in range(n)])
    U = IntegerMatrix.identity(n)
    M = GSO.Mat(A, U=U, float_type="long double")
    LLL.Reduction(M)()
    bkz = BKZReduction(M)
    for b in sorted(set([b for b in (16, 20, 24, 28, 32, 40) if b < block] + [block])):
        if os.path.exists(_STRAT):
            par = BKZ.Param(b, strategies=_STRAT, max_loops=loops, flags=BKZ.MAX_LOOPS | BKZ.AUTO_ABORT | BKZ.GH_BND)
        else:
            par = BKZ.Param(min(b, 30), max_loops=loops, flags=BKZ.MAX_LOOPS | BKZ.AUTO_ABORT)
        bkz(par)
    X = [[U[r, j] for j in range(n)] for r in range(n)]
    setmat("Xr_", X)
    pari("Xin_ = U0_ * Xr_~; nr_ = vector(#Xin_, j, (Xin_[, j]~ * Gb_ * Xin_[, j]))")
    nr = [int(c) for c in pari("nr_")]
    Xin = [[int(c) for c in col] for col in pari("Vec(Xin_)")]
    out = sorted(zip(nr, Xin), key=lambda t: t[0])
    return out
