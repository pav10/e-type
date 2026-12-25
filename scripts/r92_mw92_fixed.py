#!/usr/bin/env python3
"""Short vectors of MW92 and of its dual in the fixed sublattices of the subgroups of PSU2(47) (PLAN 8.35).
Uses <SCR>/mw92_action.json (scripts/r92_mw92_action.py; the U2-action is an ANTI-homomorphism B -> M_B, so words are
multiplied in reverse order) and <SCR>/mw92_subgroups.json (gap/r92_mw92_subs.g).  For each subgroup H: L^H and
(L^#)^H, BKZ (block min(rank, 30)) -> shortest vectors found.  Prints the best norms (exact) and the product.
If an explicit dual vector of norm v/47 is found, min(MW92) min(MW92^*) <= 16 v / 47 (min MW92 = 16, Shioda)."""
import sys, os, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r92_common import pari, SCR, setmat, getmat, bkz_vectors
D = json.load(open(SCR + "/mw92_action.json")); SUB = json.load(open(SCR + "/mw92_subgroups.json"))
setmat("G", D["G"]); setmat("A1", D["gens"][0]); setmat("A2", D["gens"][1])
pari("n = 92; Ms = [A1, A2, A1^-1, A2^-1]; Gd = G^-1; dd = denominator(Gd); Gdi = Gd * dd")
best = {"L": (None, None), "D": (None, None)}
out = []
for H in SUB:
    mats = []
    for w in H["words"]:
        pari("W = matid(n)")
        for x in w: pari("W = Ms[%d] * W" % (x if x > 0 else 2 - x))
        mats.append(str(pari("W")))
    rec = {"H": H["name"], "size": H["size"]}
    for which, gram, conv in (("L", "G", "(%s) - matid(n)"), ("D", "Gdi", "((%s)^-1)~ - matid(n)")):
        pari("EQ = matconcat(%s~); K = matkerint(EQ)" % ("[" + ",".join(conv % m for m in mats) + "]"))
        r = int(pari("#K")); rec["rank_" + which] = r
        if r == 0: continue
        pari("Gh = K~ * %s * K" % gram)
        vs = bkz_vectors(getmat("Gh"), min(r, 30))
        nr, y = vs[0]
        rec["min_" + which] = nr
        if best[which][0] is None or nr < best[which][0]: best[which] = (nr, H["name"])
    out.append(rec)
    print(rec, flush=True)
dmin = pari("%d / dd" % best["D"][0])
print("shortest vector of MW92 found in a fixed sublattice: %s (%s)" % best["L"])
print("shortest vector of MW92^* found: %s = %s (%s);  16 * that = %s = %.3f" % (best["D"][0], dmin, best["D"][1], pari("16 * %s" % dmin), float(pari("16 * %s" % dmin))))
json.dump({"subgroups": out, "best_L": best["L"], "best_dual_numerator": best["D"], "dual_denominator": int(pari("dd"))},
          open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results", "r92_mw92_fixed.json"), "w"), indent=1)
