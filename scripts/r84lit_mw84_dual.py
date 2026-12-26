#!/usr/bin/env python3
"""Short vectors of MW84 = MW(y^2 = x^3 + t^43 + 1 / F_{257^2}(t)) and of its dual.
Input results/r84lit_mw84_q257_gram.json (G even, det 257^14).  D = 257 G^-1 is the Gram matrix of sqrt(257) L^* in the
dual basis.  LLL + pruned BKZ (scripts/r92_common.bkz_vectors); every norm is recomputed in exact integers.
min L >= 16 is proved (height formula); the dual vector gives a rigorous upper bound for min L * min L^*.
usage: r84lit_mw84_dual.py [block ...]  -> results/r84lit_mw84_q257_dual.json"""
import sys, os, json, time
os.environ.setdefault("R92_SCRATCH", "/tmp/claude-0/s/163932664219/scratchpad/agentU")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r92_common import pari, setmat, getmat, bkz_vectors
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
blks = [int(x) for x in sys.argv[1:]] or [50, 56, 64]        # BKZ is randomised by the block schedule: keep the best
q = 257
G = json.load(open(os.path.join(ROOT, "results", "r84lit_mw84_q%d_gram.json" % q)))["G"]
setmat("G", G); assert pari("matdet(G) == %d^14" % q)
pari("D = %d * G^-1" % q); assert int(pari("denominator(D)")) == 1
Dm = getmat("D"); res = {}
for name, M in (("L", G), ("Ldual_x%d" % q, Dm)):
    setmat("Mx", M); best = None
    for blk in blks:
        t = time.time(); vs = bkz_vectors(M, blk)
        for nr, u in vs[:3]: assert int(pari("(%s) * Mx * (%s)~" % (u, u))) == nr
        print(name, "BKZ-%d (%.0fs):" % (blk, time.time() - t), [v[0] for v in vs[:12]], flush=True)
        if best is None or vs[0][0] < best[0][0]: best = vs
    res[name] = {"norms": [v[0] for v in best[:12]], "u": best[0][1]}
mL = res["L"]["norms"][0]; e = res["Ldual_x%d" % q]["norms"][0]
print("min L <= %d (>= 16 proved); min L* <= %d/%d = %.4f; min L * min L* <= %.3f" % (mL, e, q, e / q, mL * e / q))
print("gamma(L) = %.4f if min L = %d" % (mL / q ** (14 / 84), mL))
res["note"] = "Ldual: u = coordinates in the dual basis of the gram file, |v|^2 = u G^-1 u^T = norm/%d" % q
res["product_upper"] = mL * e / q
json.dump(res, open(os.path.join(ROOT, "results", "r84lit_mw84_q%d_dual.json" % q), "w"))
