#!/usr/bin/env python3
"""Pooled bounds for the twist families of the SL2(13)-lattice classes (PLAN 8.25).
scripts/sl2_13c_scan.py stores, for every sampled twist, the hermitian norms alpha = h(v, v) (v in N) and
beta = h(w, w) (w in N^#, the dual for B0) of the short vectors found.  For ANY totally positive real a,
   min(N, a) <= Tr(a u^2 alpha),   min((N, a)^*) <= Tr(a^-1 u^2 beta)     (u a unit of F: u v is again in N)
so every vector found for one twist bounds all the others.  The product of the two minima is evaluated at the sampled
twists and on a 60 x 60 grid of the torus {a} / (scaling, squares of units); between grid points
product(a s) <= (max s / min s) product(a).   usage: sl2_13c_pool.py [name ...]   -> results/sl2_13c_pool.json"""
import sys, json, os, math, glob
import numpy as np
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
rho = np.array([2 * math.cos(2 * math.pi * j / 7) for j in (1, 2, 3)])
V = np.array([rho**k for k in range(3)])                         # t_k = sum_s rho_s^k x_s
U1 = 2 * np.log(np.abs(rho)); U2 = 2 * np.log(np.abs(1 + rho))
units = np.array([np.exp(i * U1 + j * U2) for i in range(-4, 5) for j in range(-4, 5)])     # squares of units, embedded
def embed(t): return np.linalg.solve(V, np.array([float(eval(x.replace("/", "/1.0/") if "/" in x else x)) for x in t]))
def frac(x):
    from fractions import Fraction
    return float(Fraction(x))
def embt(t): return np.linalg.solve(V, np.array([frac(x) for x in t]))
def bound(A, B, s):
    """s: embeddings of a (positive reals).  A, B: arrays (m, 3) of embeddings of alpha, beta."""
    m1 = np.min((A[:, None, :] * units[None, :, :]) @ s); m2 = np.min((B[:, None, :] * units[None, :, :]) @ (1 / s))
    return m1 * m2
names = sys.argv[1:] or [os.path.basename(f)[14:-5] for f in sorted(glob.glob(R + "/results/sl2_13c_scanv_*.json"))]
out = {}; K = 60
cell = math.exp(max(U1[k] / K + U2[k] / K for k in range(3)) - min(U1[k] / K + U2[k] / K for k in range(3)))
for name in names:
    D = json.load(open(R + "/results/sl2_13c_scanv_%s.json" % name)); rows = D["rows"]
    A = np.array([embt(r["alpha"]) for r in rows]); B = np.array([embt(r["beta"]) for r in rows])
    assert A.min() > 0 and B.min() > 0
    best = (0, None)
    for r in rows:
        s = np.array([r["a"][0] + r["a"][1] * x + r["a"][2] * x * x for x in rho])
        p = bound(A, B, s); assert p <= r["product"] * (1 + 1e-9), (name, r["a"], p, r["product"])
        r["pooled"] = p
        if p > best[0]: best = (p, r)
    grid = max(bound(A, B, np.exp(i / K * U1 + j / K * U2)) for i in range(K) for j in range(K))
    out[name] = {"scan_best": D["best"], "pooled_best": best[0], "at": best[1]["a"], "det": best[1]["det"], "grid_max": grid, "family_bound": grid * cell}
    print("%-10s BKZ-%d scan best %.2f -> pooled best at the %d sampled twists %.3f (a = %s, det %s); whole real family <= %.2f (grid %.2f x %.3f)"
          % (name, D["block"], D["best"], len(rows), best[0], best[1]["a"], best[1]["det"], grid * cell, grid, cell), flush=True)
old = json.load(open(R + "/results/sl2_13c_pool.json")) if os.path.exists(R + "/results/sl2_13c_pool.json") else {}
old.update(out); json.dump(old, open(R + "/results/sl2_13c_pool.json", "w"), indent=0)
print("classes: %d; maximum of the pooled sample products %.3f; maximum bound for a real family %.2f" % (len(old), max(v["pooled_best"] for v in old.values()), max(v["family_bound"] for v in old.values())))
