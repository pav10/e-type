#!/usr/bin/env python3
"""r64g: upper bounds for min(X) min(X^#) for every G-lattice class X of an absolutely irreducible module with End = Q
(unique invariant form up to scale), from the local classes of gap/r64g_local.g.  Global classes = tuples of local classes
(End = Q: lattices are isomorphic iff they differ by a scalar), X = intersection of the chosen local lattices.
Every number printed is a product of norms of explicit vectors (BKZ, fpylll): a rigorous UPPER bound.
With 'exact', the minimum of X and X^# is confirmed by full enumeration (fpylll) below the BKZ value.
usage: r64g_bound.py tag [block] [exact]   (reads agentR/lat/T_<tag>.json and agentR/lat/<tag>_loc.json)"""
import sys, os, json, itertools, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
os.environ.setdefault("R92_SCRATCH", "/tmp/claude-0/s/163932664219/scratchpad/agentR")
import r92_common as C
pari = C.pari
LAT = "/tmp/claude-0/s/163932664219/scratchpad/agentR/lat/"
tag = sys.argv[1]; block = int(sys.argv[2]) if len(sys.argv) > 2 else 30; exact = "exact" in sys.argv
D = json.load(open(LAT + "T_%s.json" % tag)); n = D["rank"]
loc = json.loads(open(LAT + "%s_loc.json" % tag).read().replace("\\\n", "").replace("\n", ""))
C.setmat("G0", D["gram"])
T = lambda M: [list(r) for r in zip(*M)]

def svp_exact(G, ub):
    """exact minimum of the integral Gram G (<= ub): fpylll enumeration after BKZ; returns the exact minimum."""
    from fpylll import IntegerMatrix, GSO, LLL, BKZ, Enumeration, EnumerationError
    import numpy as np
    C.setmat("Ge_", G); pari("Ue_ = qflllgram(Ge_, 1); Gl_ = Ue_~ * Ge_ * Ue_")
    Gl = C.getmat("Gl_"); m = len(Gl)
    A = IntegerMatrix.from_matrix(Gl)
    M = GSO.Mat(A, gram=True, float_type="long double"); M.update_gso()
    LLL.Reduction(M)()
    from fpylll.algorithms.bkz2 import BKZReduction
    BKZReduction(M)(BKZ.Param(24, max_loops=4, flags=BKZ.MAX_LOOPS | BKZ.AUTO_ABORT))
    try:
        sol = Enumeration(M).enumerate(0, m, ub - 0.5, 0)       # strictly below ub
        return min(int(round(s[0])) for s in sol) if sol else ub
    except EnumerationError:
        return ub

res = []
choices = [range(len(c["lattices"])) for c in loc]
for t0 in itertools.product(*choices):
    tt = time.time()
    pari("Cx = matid(%d)" % n)
    for c, k in zip(loc, t0):
        C.setmat("Xp", T(c["lattices"][k])); pari("Cx = C_lint(Cx, Xp)") if False else pari("Cx = lint(Cx, Xp)")
    pari("Gx = Cx~ * G0 * Cx; Gx = Gx / content(Gx); dx = matdet(Gx); Hd = Gx^-1; den = denominator(Hd); Hd = Hd * den")
    Gx = C.getmat("Gx"); Hd = C.getmat("Hd"); den = int(pari("den"))
    v1 = C.bkz_vectors(Gx, block=block)[0][0]
    v2 = C.bkz_vectors(Hd, block=block)[0][0]
    if exact:
        v1 = svp_exact(Gx, v1); v2 = svp_exact(Hd, v2)
    prod = v1 * v2 / den
    even = bool(pari("vecmin(vector(#Gx, i, Gx[i,i] % 2 == 0))"))
    rec = {"class": list(t0), "det": str(pari("factor(dx)")).replace(" ", ""), "even": even, "min": v1,
           "min_dual": "%d/%d" % (v2, den), "product": prod, "exact": exact}
    res.append(rec)
    print(rec, "(%.0fs)" % (time.time() - tt), flush=True)
json.dump(res, open("/home/user/e-type/results/r64g_bound_%s.json" % tag, "w"), indent=1)
print("max product over classes:", max(r["product"] for r in res))
