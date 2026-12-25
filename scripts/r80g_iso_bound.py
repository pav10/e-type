#!/usr/bin/env python3
# (r80g: copy of scripts/r92_iso_bound.py writing results/r80g_iso_<th>.json; used for PSL2(41), theta_7 of rank 40.)
"""Rigorous bound for ALL PSL2(47)-lattices, with ALL invariant forms, in an isotypic representation V = 2.theta
(theta rational of degree 46, End_G(V) = M2(Q)) (PLAN 8.35).

Local theory: at a prime p where the theta-lattices form a chain M0 > M1 > p M0 (two local types), every G-lattice
in theta_p (x) Q_p^2 is M0 (x) N1 + M1 (x) N2 with N1 >= N2 >= p N1:  types P0 (N2 = N1), P1 (N2 = p N1), E (index p).
Hence every G-lattice X of V satisfies Z <= X <= Y with Z = M_Z (x) N, Y = M_Y (x) N (one global N), where per prime
  P0: (M_Z, M_Y) = (M0, M0),  P1: (M1, M1),  E: (M1, M0) or (p M0, M1).
Every invariant form is B_theta (x) S, S positive binary, and (Y, B (x) S)^# = Y^# (x) N^# with S^-1.  Pure tensors give
  min(X) <= min(M_Z) min_N(S),   min(X^#) <= min(Y^#) <= min(M_Y^#) min_{N^#}(S^-1),
and min_N(S) min_{N^#}(S^-1) = min_N(S)^2 / det_N(S) <= gamma_2^2 = 4/3.  So
  min(X) min(X^#) <= (4/3) min(M_Z) min(M_Y^#)       for every twist S.
The minima of the rank-46 lattices are computed exactly (fpylll SVP after BKZ).
usage: r92_iso_bound.py thname   (needs <SCR>/<thname>.json and <SCR>/<thname>_types.json)"""
import sys, os, json, itertools, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r92_common import pari, R, SCR, setmat, getmat
name = sys.argv[1]; t0 = time.time()
D = json.load(open(SCR + "/%s.json" % name)); T = json.load(open(SCR + "/%s_types.json" % name))
n = len(D["G"]); setmat("Gf", D["G"]); pari("n = %d" % n)
multi = sorted(int(p) for p, v in T["types"].items() if len(v) > 1)
assert all(len(T["types"][str(p)]) == 2 for p in multi), "expected chains of two types"

def svp(Gname):
    """minimum of the lattice with INTEGER Gram matrix in GP variable Gname: BKZ-20, then full enumeration (fpylll) with
    radius = the shortest basis vector; the vector found is re-evaluated exactly with the integer Gram matrix."""
    from fpylll import IntegerMatrix, GSO, LLL, BKZ, Enumeration
    from fpylll.algorithms.bkz2 import BKZReduction
    import numpy as np
    pari("Gs_ = %s; U_ = qflllgram(Gs_, 1); Gs_ = U_~ * Gs_ * U_" % Gname)
    G = getmat("Gs_"); m = len(G)
    Rm = np.linalg.cholesky(np.array(G, dtype=np.float64)).T
    sc = 2.0 ** 36 / float(np.sqrt(max(G[i][i] for i in range(m))))
    A = IntegerMatrix.from_matrix([[int(round(sc * Rm[i, j])) for i in range(m)] for j in range(m)])
    U = IntegerMatrix.identity(m)
    M = GSO.Mat(A, U=U, float_type="long double"); LLL.Reduction(M)()
    BKZReduction(M)(BKZ.Param(20, max_loops=8, flags=BKZ.MAX_LOOPS | BKZ.AUTO_ABORT)); M.update_gso()
    E = Enumeration(M, nr_solutions=1)
    sol = E.enumerate(0, m, M.get_r(0, 0) * 1.001, 0)
    c = [int(round(x)) for x in sol[0][1]]
    x = [sum(c[i] * U[i, j] for i in range(m)) for j in range(m)]
    nr = sum(x[i] * G[i][j] * x[j] for i in range(m) for j in range(m))
    assert abs(nr - sol[0][0] / sc ** 2) <= 1e-6 * nr, (nr, sol[0][0] / sc ** 2)
    return nr, None

def lattice(choice):
    """choice: dict p -> 'M0' | 'M1' | 'pM0'; returns GP basis expression of the theta-lattice"""
    pari("X = matid(n)")
    for p in multi:
        c = choice[p]
        if c == "M0": continue
        C1 = T["types"][str(p)][1]["C"] if T["types"][str(p)][0]["C"] == "C0" else T["types"][str(p)][0]["C"]
        if c == "M1": pari("Y = %s; X = lint(X, Y)" % C1)
        else: pari("Y = %d * matid(n); X = lint(X, Y)" % p)
    return str(pari("mathnf(X)")).replace(" ", "")

def minimum(Cs, dual=False):
    pari("Cx = %s; Gx = Cx~ * Gf * Cx" % Cs)
    if dual: pari("Gx = Gx^-1")
    pari("dx = denominator(Gx); Gxi = Gx * dx")
    v, _ = svp("Gxi")
    return pari("%s / dx" % v)

n = len(D["G"])
lat = {}
for combo in itertools.product(["M0", "M1", "pM0"], repeat=len(multi)):
    ch = dict(zip(multi, combo))
    if any(c == "pM0" for c in combo) and False: pass
    lat[combo] = lattice(ch)
mins = {}
for combo, Cs in lat.items():
    mins[combo] = (minimum(Cs), minimum(Cs, dual=True))
    print("theta-lattice %s: min %s, min dual %s, product %.3f" % (combo, mins[combo][0], mins[combo][1], float(mins[combo][0] * mins[combo][1])), flush=True)
# 2.theta classes: per prime P0, P1, E
res = []
opts = {"P0": [("M0", "M0")], "P1": [("M1", "M1")], "E": [("M1", "M0"), ("pM0", "M1")]}
for types in itertools.product(["P0", "P1", "E"], repeat=len(multi)):
    best = None
    for sel in itertools.product(*[opts[t] for t in types]):
        z = tuple(s[0] for s in sel); y = tuple(s[1] for s in sel)
        b = pari("4/3 * %s * %s" % (mins[z][0], mins[y][1]))
        if best is None or b < best[0]: best = (b, z, y)
    res.append({"types": dict(zip(map(str, multi), types)), "bound": str(best[0]), "bound_float": float(best[0]), "Z": best[1], "Y": best[2]})
    print("2.theta class %s: min(X) min(X^#) <= 4/3 * min(M_Z) min(M_Y^#) = %s = %.3f   (Z = %s, Y = %s)" % (dict(zip(multi, types)), best[0], float(best[0]), best[1], best[2]), flush=True)
out = {"theta": name, "primes": multi, "theta_lattices": {"/".join(k): [str(v[0]), str(v[1])] for k, v in mins.items()}, "classes": res,
       "max_bound": max(r["bound_float"] for r in res)}
json.dump(out, open(R + "/results/r80g_iso_%s.json" % name, "w"), indent=1)
print("max over all classes and twists: %.3f (%.0fs)" % (out["max_bound"], time.time() - t0))
