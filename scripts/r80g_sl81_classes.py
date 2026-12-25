#!/usr/bin/env python3
"""SL2(81)-lattices in the rational 80-dimensional representation (2 eta, End = definite quaternion algebra over Q ramified
at 3 and infinity).  Input: <SCR>/w81/sl81.json (scripts/r80g_weil81.py) and <SCR>/w81/sl81_types.json
(scripts/r80g_iso_local.py sl81).  At p = 2, 5, 41 the reduction is W + W with W absolutely irreducible, so every
lattice is locally M (x) Lambda (one type); at p = 3 there are the local types found by the MeatAxe.  For each type at 3:
the lattice X (L-coordinates), the unique invariant form (up to scaling) as a primitive integral Gram matrix, det, evenness,
and BKZ upper bounds for min X and min X^# (exact vectors; upper bounds only).
Output: <SCR>/w81/sl81_classes.json.   usage: r80g_sl81_classes.py [block]"""
import sys, os, json
from fractions import Fraction as Fr
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
os.environ.setdefault("R92_SCRATCH", "/tmp/claude-0/s/163932664219/scratchpad/agentN/w81")
from r92_common import pari, setmat, getmat, SCR, bkz_vectors
block = int(sys.argv[1]) if len(sys.argv) > 1 else 20
D = json.load(open(SCR + "/sl81.json")); T = json.load(open(SCR + "/sl81_types.json"))
setmat("G0", D["G"]); n = len(D["G"])
out = []
for k, t in enumerate(T["types"]["3"]):
    pari("X = %s" % (t["C"] if t["C"] != "C0" else "matid(%d)" % n))
    pari("Gx = X~ * G0 * X; Gx = Gx / content(Gx); Gi = Gx^-1; dd = denominator(Gi); Gd = Gi * dd")
    det = str(pari("factor(matdet(Gx))")); ev = bool(pari("vecmax(vector(#Gx, i, Gx[i,i] % 2)) == 0"))
    v = bkz_vectors(getmat("Gx"), block=block); vd = bkz_vectors(getmat("Gd"), block=block)
    m = v[0][0]; md = Fr(vd[0][0], int(pari("dd")))
    rec = {"type": k, "sig": t["sig"], "det": det, "even": ev, "level_den": int(pari("dd")), "min_ub": m, "dualmin_ub": str(md),
           "product_ub": float(m * md), "G": getmat("Gx")}
    out.append(rec)
    print("type %d at 3: det %s even %s  min <= %d  min* <= %s  product <= %.3f" % (k, det, ev, m, md, float(m * md)), flush=True)
json.dump(out, open(SCR + "/sl81_classes.json", "w"))
