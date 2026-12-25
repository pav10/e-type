#!/usr/bin/env python3
# (r80g: copy of scripts/r92_boundIso.py using r80g_scanIso and results/r80g_iso_*.json, results/r80g_iso_pool.json.)
"""Evaluate the pooled bound for a class X = M_a (+) M_b of 2.theta from the samples of scripts/r92_scanIso.py (PLAN 8.35).
For every coset representative r of SL2(Z)/Gamma_0(N), on the region {tau in F : y <= y*} of the standard domain,
  P(r~ S(tau) r) <= min_v tr(S H_v) * min_y tr(S^-1 H_y)      (pooled vectors of all samples; v in X, y in X^#_I),
on a grid of mesh h (in x and y) with the factor exp(2 d), d = hyperbolic half-diagonal of a cell; outside the region
P <= c / y*^2 with c = min(M_b) min(M_a^#) (pure tensors).  y* is chosen so that both parts balance.
usage: r92_boundIso.py thname types block      -> results/r80g_iso_pool.json (updated)"""
import sys, os, json, math
import numpy as np
from fractions import Fraction
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
SCR = os.environ.get("R92_SCRATCH", "/tmp/claude-0/s/163932664219/scratchpad/agentJ")
R0 = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
thname, tspec, block = sys.argv[1], sys.argv[2].split(","), int(sys.argv[3])
sys.argv = [sys.argv[0], thname, sys.argv[2], str(block), "1"]
import r80g_scanIso as SI
cname = SI.cname
rows = json.load(open(SCR + "/iso_scan_%s_b%d.json" % (cname, block)))
fr = lambda x: float(Fraction(x))
A = np.array([[fr(a) for a in v] for r in rows for v in r["alpha"]]); B = np.array([[fr(b) for b in v] for r in rows for v in r["beta"]])
# pure tensors from exact rank-46 minima (results/r92_iso_<th>.json)
TL = json.load(open(R0 + "/results/r80g_iso_%s.json" % thname))["theta_lattices"]
def key(u): return "/".join("M0" if k == 0 else "M1" for k in u)
mb = fr(TL[key(SI.ub)][0]); mad = fr(TL[key(SI.ua)][1]); c = mb * mad
pure_v, pure_d = [], []
for e1 in range(-4, 5):
    for e2 in range(-4, 5):
        if math.gcd(e1, e2) != 1: continue
        pure_v.append([e1 * e1 * mb, e1 * e2 * mb, e2 * e2 * mb]); pure_d.append([e1 * e1 * mad, e1 * e2 * mad, e2 * e2 * mad])
A = np.vstack([A, np.array(pure_v)]); B = np.vstack([B, np.array(pure_d)])
assert A[:, 0].min() >= 0 and A[:, 2].min() >= 0
reps = SI.coset_reps(SI.N)

def evaluate(ystar, h=0.002):
    worst = 0.0; arg = None
    xs = np.arange(-0.5, 0.5 + 1e-12, h)
    pts = []
    for x in xs:
        y0 = math.sqrt(max(0.0, 1 - x * x))
        for y in np.arange(y0, ystar + h, h): pts.append((x, y))
    pts = np.array(pts); X, Y = pts[:, 0], pts[:, 1]
    S11 = 1 / Y; S12 = -X / Y; S22 = (X * X + Y * Y) / Y
    dcell = math.asinh(h / (2 * math.sqrt(3) / 2)) * math.sqrt(2)       # half-diagonal hyperbolic distance bound, y >= sqrt(3)/2
    # hyperbolic radius of the region around its centre (0, yc): prune vectors that cannot be minimal anywhere in it
    yc = (math.sqrt(3) / 2 + ystar) / 2
    bnd = [(x, y) for x in np.linspace(-0.5, 0.5, 41) for y in (math.sqrt(1 - x * x), ystar)]
    Dr = max(math.acosh(1 + (x * x + (y - yc) ** 2) / (2 * y * yc)) for x, y in bnd) + 1e-6
    for (a, b), (cc, d) in reps:
        def tr(S11, S12, S22):
            return (a * (S11 * a + S12 * cc) + cc * (S12 * a + S22 * cc), a * (S11 * b + S12 * d) + cc * (S12 * b + S22 * d),
                    b * (S11 * b + S12 * d) + d * (S12 * b + S22 * d))
        c11, c12, c22 = tr(1 / yc, 0.0, yc)
        fa = c11 * A[:, 0] + 2 * c12 * A[:, 1] + c22 * A[:, 2]; Ak = A[fa <= fa.min() * math.exp(2 * Dr) * (1 + 1e-9)]
        gb = c22 * B[:, 0] - 2 * c12 * B[:, 1] + c11 * B[:, 2]; Bk = B[gb <= gb.min() * math.exp(2 * Dr) * (1 + 1e-9)]
        # r~ S r
        T11 = a * (S11 * a + S12 * cc) + cc * (S12 * a + S22 * cc)
        T12 = a * (S11 * b + S12 * d) + cc * (S12 * b + S22 * d)
        T22 = b * (S11 * b + S12 * d) + d * (S12 * b + S22 * d)
        f = np.empty(len(T11)); g = np.empty(len(T11))
        ch = max(1, 2 * 10 ** 7 // max(len(Ak), len(Bk), 1))           # chunks: memory O(2e7) doubles
        for s0 in range(0, len(T11), ch):
            sl = slice(s0, s0 + ch)
            f[sl] = np.min(np.outer(T11[sl], Ak[:, 0]) + 2 * np.outer(T12[sl], Ak[:, 1]) + np.outer(T22[sl], Ak[:, 2]), axis=1)
            g[sl] = np.min(np.outer(T22[sl], Bk[:, 0]) - 2 * np.outer(T12[sl], Bk[:, 1]) + np.outer(T11[sl], Bk[:, 2]), axis=1)   # S^-1 = [[T22, -T12], [-T12, T11]]
        p = f * g; i = int(np.argmax(p))
        if p[i] > worst: worst = float(p[i]); arg = ((a, b, cc, d), float(X[i]), float(Y[i]))
    return worst * math.exp(2 * dcell), arg

lo = math.sqrt(3) / 2 + 1e-9
ystar = max(lo + 0.002, math.sqrt(c / 80.0))
best = None
for it in range(6):
    gb, arg = evaluate(ystar)
    tail = c / ystar ** 2
    print("  y* = %.4f: grid bound %.3f (at r=%s x=%.3f y=%.3f), cusp part c/y*^2 = %.3f" % (ystar, gb, arg[0], arg[1], arg[2], tail), flush=True)
    best = max(gb, tail)
    if tail <= gb * 1.001: break
    ystar = math.sqrt(c / gb) + 0.001
res = {"class": cname, "components": [list(SI.ua), list(SI.ub)], "level": SI.N, "samples": len(rows), "block": block,
       "c_pure": c, "ystar": ystar, "grid_bound": gb, "bound": best}
f = R0 + "/results/r80g_iso_pool.json"
allr = json.load(open(f)) if os.path.exists(f) else {}
allr[cname] = res; json.dump(allr, open(f, "w"), indent=1)
print("%s: level %d, %d samples: min(X) min(X^#) <= %.3f for every invariant form" % (cname, SI.N, len(rows), best))
