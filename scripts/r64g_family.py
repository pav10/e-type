#!/usr/bin/env python3
"""r64g: pooled upper bound for min(X) min(X^#) over ALL invariant forms on an absolutely irreducible module with
End_G(V) = F totally real of degree e (forms B_a = Tr_F(a h), a >> 0), for every G-lattice class X (O_F-stable, class
number 1: classes = tuples of local classes of gap/r64g_local.g, X = intersection).
For v in V write h_i(v) (i = 1..e) for the components of the form at the real places, so B_a(v) = sum_i a_i h_i(v); for
w in X^# (dual for a = 1) the dual norm under B_a is sum_i h_i(w)/a_i.  Hence for a pool of explicit vectors v in X,
w in X^#,  P(a) <= min_v sum a_i h_i(v) * min_w sum h_i(w)/a_i.   P is invariant under a -> lambda a and a -> a u^2
(u in O_F^*), so a ranges over T = R^{e-1} / 2 Log(O_F^*).  Continuity: P(a s) <= (max s / min s) P(a).  The bound
is the maximum over a grid on a fundamental domain of T of the pooled value times the cell factor exp(diam).
Vectors: BKZ (fpylll) on X and X^# at sample points (real Gram rounded to integers; the norms are recomputed exactly
from integer forms s_k(v) = v~ G Om_k v).
usage: r64g_family.py tag samples_per_dim grid_per_dim [block]"""
import sys, os, json, itertools, time, math
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
os.environ.setdefault("R92_SCRATCH", "/tmp/claude-0/s/163932664219/scratchpad/agentR")
import r92_common as C
pari = C.pari
LAT = "/tmp/claude-0/s/163932664219/scratchpad/agentR/lat/"
tag = sys.argv[1]; ns = int(sys.argv[2]); ng = int(sys.argv[3]); block = int(sys.argv[4]) if len(sys.argv) > 4 else 24
P = json.load(open(LAT + "P_%s.json" % tag)); n = P["rank"]; e = P["e"]
loc = json.loads(open(LAT + "%s_loc.json" % tag).read().replace("\\\n", "").replace("\n", ""))
C.setmat("G1", P["gram"])
for k, M in enumerate(P["Om"]): C.setmat("Om%d" % k, M)
pari("f = %s; nf = nfinit(f); zk = nf.zk" % P["f"])
E = np.array([[float(pari("real(subst(zk[%d], x, polroots(f)[%d]))" % (k + 1, i + 1))) for i in range(e)] for k in range(e)])
Einv = np.linalg.inv(E)                         # h = Einv @ s ;  s_k = sum_i E[k, i] h_i
# unit lattice: 2 log|sigma_i(u)|
U = [[2 * math.log(abs(float(pari("real(subst(lift(%s), x, polroots(f)[%d]))" % (u, i + 1))))) for i in range(e)] for u in pari("%s" % P["units"])] if False else None
units = pari(P["units"])
U = np.array([[2 * math.log(abs(float(pari("real(subst(lift(%s), x, polroots(f)[%d]))" % (u, i + 1))))) for i in range(e)] for u in units])
assert U.shape == (e - 1, e) and np.allclose(U.sum(axis=1), 0)
T = lambda M: [list(r) for r in zip(*M)]

def comps(S, X):
    """S: list of e integer matrices (forms s_k on the lattice basis), X: list of integer coefficient vectors -> h-components"""
    out = []
    for v in X:
        v = np.array(v, dtype=np.float64)
        s = np.array([v @ Sk @ v for Sk in S])
        out.append(Einv @ s)
    return np.array(out)

def bkz_pool(H, alpha, block):
    """H: list of e float Gram matrices of h_i on a basis; returns coefficient vectors of a BKZ basis for sum alpha_i H_i"""
    Gr = sum(a * Hi for a, Hi in zip(alpha, H))
    sc = 2.0 ** 44 / Gr.diagonal().max()
    Gi = [[int(round(sc * Gr[i, j])) for j in range(n)] for i in range(n)]
    return [v for _, v in C.bkz_vectors(Gi, block=block, loops=4)]

res = []
choices = [range(len(c["lattices"])) for c in loc]
for t0 in itertools.product(*choices):
    tt = time.time()
    pari("Cx = matid(%d)" % n)
    for c, k in zip(loc, t0):
        C.setmat("Xp", T(c["lattices"][k])); pari("Cx = lint(Cx, Xp)")
    pari("Gx = Cx~ * G1 * Cx; Ux = qflllgram(Gx, 1); Cx = Cx * Ux; Gx = Ux~ * Gx * Ux; Dx = Cx * Gx^-1; dd = denominator(Dx); Dx = Dx * dd; Ud = qflllgram(Dx~ * G1 * Dx, 1); Dx = Dx * Ud")       # dual basis (scaled by dd)
    S = [np.array(C.getmat("Cx~ * G1 * Om%d * Cx" % k), dtype=np.float64) for k in range(e)]
    Sd = [np.array(C.getmat("Dx~ * G1 * Om%d * Dx" % k), dtype=np.float64) / int(pari("dd")) ** 2 for k in range(e)]
    H = [sum(Einv[i, k] * S[k] for k in range(e)) for i in range(e)]
    Hd = [sum(Einv[i, k] * Sd[k] for k in range(e)) for i in range(e)]
    detinfo = str(pari("factor(matdet(Gx))")).replace(" ", "")
    # samples on the fundamental domain x in [0,1)^{e-1}, tau = x U
    pool, poold = [], []
    for x in itertools.product(*[[(j + 0.5) / ns for j in range(ns)]] * (e - 1)):
        tau = np.array(x) @ U; alpha = np.exp(tau - tau.mean())
        pool += list(comps(S, bkz_pool(H, alpha, block)))
        poold += list(comps(Sd, bkz_pool(Hd, 1 / alpha, block)))
    pool = np.array(pool); poold = np.array(poold)
    # grid evaluation with cell factor
    best, arg = 0.0, None
    step = 1.0 / ng
    diam = max(np.abs(np.array(d) @ U).max() - (-np.abs(np.array(d) @ U)).max() if False else 0 for d in [0])
    # cell factor: for x within a cell of side step centred at a grid point, tau differs by y U with |y_j| <= step/2;
    # max s / min s <= exp(max_i (yU)_i - min_i (yU)_i) <= exp(sum_j (step/2) (max U_j - min U_j))
    cf = math.exp(sum((step / 2) * (U[j].max() - U[j].min()) for j in range(e - 1)))
    grid = np.array(list(itertools.product(*[[(j + 0.5) / ng for j in range(ng)]] * (e - 1))))
    for c0 in range(0, len(grid), 20000):
        X = grid[c0:c0 + 20000]; tau = X @ U; tau = tau - tau.mean(axis=1, keepdims=True); A = np.exp(tau)
        vals = (pool @ A.T).min(axis=0) * (poold @ (1 / A).T).min(axis=0)
        j = int(vals.argmax())
        if vals[j] > best: best, arg = float(vals[j]), list(X[j])
    rec = {"class": list(t0), "det_trace_form": detinfo, "pooled_max_on_grid": best, "cell_factor": cf, "bound": best * cf,
           "argmax": list(arg), "pool": [len(pool), len(poold)], "samples_per_dim": ns, "grid_per_dim": ng}
    res.append(rec); print(rec, "(%.0fs)" % (time.time() - tt), flush=True)
json.dump(res, open("/home/user/e-type/results/r64g_family_%s.json" % tag, "w"), indent=1)
print("bound over all classes and forms:", max(r["bound"] for r in res))
