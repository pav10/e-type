#!/usr/bin/env python3
"""Common set-up for the SL2(13) rank-72 class enumeration (PLAN 8.25).  Column convention: lattices are given by a
basis matrix C (columns, in coordinates of the lattice M of results/sl2_13c_lattice.json); G acts by S, T on the left.
Provides (in the PARI session `pari`): B0, B1, B2, S, T, rho, the commutant basis Dq (12 matrices, a Q-basis of
D = End_G(W)), and the GP functions
  gorder(C)      Z-basis (12 matrices in M-coordinates) of End_G(C) = {phi in D : phi C <= C}
  ghom(C1, C2)   Z-basis of Hom_G(C1, C2) = {phi in D : phi C1 <= C2}
  nform(L)       Gram matrix of  Tr_{F/Q} nrd  on the Z-span of the list L (nrd(phi) = phi phi^*, * = adjoint for B0)
The commutant is computed once by averaging over the group and cached in results/sl2_13c_commutant.json."""
import sys, json, os, time
import numpy as np
import cypari2
pari = cypari2.Pari(); pari.allocatemem(3 * 10**9)
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
DATA = json.load(open(R + "/results/sl2_13c_lattice.json")); n = 72
def setmat(name, rows): pari("%s = %s" % (name, "[" + ";".join(",".join(map(str, r)) for r in rows) + "]"))
def getmat(expr): return [[int(c) for c in r] for r in pari("Vec((%s)~)" % expr)]
for k in ("B0", "B1", "B2", "S", "T", "rho"): setmat(k, DATA[k])
pari("n = 72; B0i = B0^-1")
def commutant():
    f = R + "/results/sl2_13c_commutant.json"
    if os.path.exists(f): return json.load(open(f))
    S = np.array(DATA["S"], dtype=np.int64); T = np.array(DATA["T"], dtype=np.int64); B0 = np.array(DATA["B0"], dtype=np.int64)
    els = [np.eye(n, dtype=np.int64)]; seen = {els[0].tobytes()}; k = 0
    while k < len(els):
        g = els[k]; k += 1
        for X in (S, T):
            h = X @ g
            if h.tobytes() not in seen: seen.add(h.tobytes()); els.append(h)
    assert len(els) == 2184, len(els)
    A = np.stack(els).astype(np.float64)                      # entries are small; float64 sums are exact here
    assert np.abs(A).max() < 2**20
    out = []; rng = np.random.default_rng(1); rows = []
    while len(out) < 12:
        i, j = rng.integers(0, n, 2)
        Y = np.einsum("ga,gb->ab", A[:, :, i], A[:, :, j])    # sum_g g E_ij g^T ;  Y B0 commutes with G
        X = np.rint(Y).astype(np.int64) @ B0
        assert (X @ S == S @ X).all() and (X @ T == T @ X).all()
        r2 = np.linalg.matrix_rank(np.array(rows + [X.flatten().astype(np.float64)]))
        if r2 > len(rows): rows.append(X.flatten().astype(np.float64)); out.append(X.tolist())
    json.dump(out, open(f, "w"))
    return out
_c = commutant()
for i, X in enumerate(_c): setmat("Dq%d" % i, X)
pari("Dq = [" + ",".join("Dq%d" % i for i in range(12)) + "]")
assert pari("vecmin(vector(12, i, Dq[i]*S == S*Dq[i] && Dq[i]*T == T*Dq[i]))")
pari("""ghom(C1, C2) = { my(Ci = C2^-1, A = matconcat(vector(12, i, concat(Vec(Ci * Dq[i] * C1)))), U);
  U = matinverseimage(A, matrixqz(A * denominator(A), -2));
  vector(12, j, sum(i = 1, 12, U[i, j] * Dq[i])); }""")
pari("gorder(C) = ghom(C, C)")
pari("nform(L) = matrix(#L, #L, i, j, trace(L[i] * B0i * L[j]~ * B0) / 24)")
