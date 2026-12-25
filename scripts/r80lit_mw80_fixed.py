#!/usr/bin/env python3
"""Short vectors of MW80^* (and MW80) in twisted fixed sublattices {v : h v = chi(h) v (h in H)} for the subgroup
classes H of SU2(41) = SL2(41) (gap/r80lit_mw80_subs.g) and chi(h_i) in mu_6 = <-1, omega> (omega = x -> w x, central).
Here -I in SL2(41) acts as -1 on MW80 (x has degree 14, y degree 21), so untwisted fixed lattices of even-order H vanish.
Any vector found is an exact element of L^* (resp. L), so its norm is a rigorous upper bound for the minimum.
Input <SCR>/mw80_action.json, <SCR>/mw80_subgroups.json.  Output results/r80_mw80_fixed.json."""
import sys, os, json, itertools
os.environ.setdefault("R92_SCRATCH", "/tmp/claude-0/s/163932664219/scratchpad/agentM")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r92_common import pari, SCR, setmat, getmat, bkz_vectors
D = json.load(open(SCR + "/mw80_action.json")); SUB = json.load(open(SCR + "/mw80_subgroups.json"))
setmat("G", D["G"]); setmat("A1", D["gens"][0]); setmat("A2", D["gens"][1]); setmat("Wm", D["omega"])
pari("n = 80; Ms = [A1, A2, A1^-1, A2^-1]; Gd = G^-1; dd = denominator(Gd); Gdi = Gd * dd")
assert pari("Wm^3 == matid(n) && Wm != matid(n)")
pari("mu = [matid(n), -matid(n), Wm, -Wm, Wm^2, -Wm^2]")   # orders 1,2,3,6,3,6
mu_ord = [1, 2, 3, 6, 3, 6]
best = {"L": (None, None), "D": (None, None)}
out = []; seen = set()
for H in SUB:
    mats = []
    for w in H["words"]:
        pari("W = matid(n)")
        for x in w: pari("W = Ms[%d] * W" % (x if x > 0 else 2 - x))
        mats.append(str(pari("W")))
    ords = [int(pari("my(X = %s, k = 1, Y = X); while (Y != matid(n), Y = Y * X; k++); k" % m)) for m in mats]
    for chi in itertools.product(range(6), repeat=len(mats)):
        if any(ords[i] % mu_ord[c] for i, c in enumerate(chi)): continue
        rec = {"H": H["name"], "size": H["size"], "chi": list(chi)}
        for which, gram, conv in (("L", "G", "(%s) - mu[%d]"), ("D", "Gdi", "((%s)^-1)~ - (mu[%d]^-1)~")):
            pari("EQ = matconcat(%s~); K = matkerint(EQ)" % ("[" + ",".join(conv % (m, c + 1) for m, c in zip(mats, chi)) + "]"))
            r = int(pari("#K")); rec["rank_" + which] = r
            if r == 0: break
            pari("Gh = K~ * %s * K" % gram)
            key = (which, str(pari("matdet(Gh)")), r, H["size"])
            vs = bkz_vectors(getmat("Gh"), min(r, 30))
            nr, y = vs[0]
            rec["min_" + which] = nr
            if which == "D": rec["vec_D"] = [int(c) for c in pari("K * %s~" % y)]
            if best[which][0] is None or nr < best[which][0]: best[which] = (nr, H["name"] + str(chi))
        if rec.get("rank_L", 0) == 0: continue
        out.append(rec)
        print({k: v for k, v in rec.items() if k != "vec_D"}, flush=True)
dmin = pari("%d / dd" % best["D"][0])
print("shortest MW80 vector in a fixed sublattice: %s (%s)" % best["L"])
print("shortest MW80^* vector found: %s/%s = %s (%s);  14 * that = %.3f" % (best["D"][0], pari("dd"), dmin, best["D"][1], float(pari("14 * %s" % dmin))))
json.dump({"subgroups": out, "best_L": best["L"], "best_dual_numerator": best["D"], "dual_denominator": int(pari("dd")),
           "note": "vec_D = coordinates in the dual basis of results/r80_mw80_gram.json (|v|^2 = v G^-1 v / 1)"},
          open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results", "r80_mw80_fixed.json"), "w"), indent=0)
