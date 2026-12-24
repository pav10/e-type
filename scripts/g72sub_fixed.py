#!/usr/bin/env python3
"""Fixed-lattice bound for sublattices of Gamma72 invariant under a subgroup K of Aut(Gamma72) (any even unimodular M
works the same way).

Lemma.  Let L = {x in M : x.W = 0 mod p} with W < M/pM, K <= Aut(M) with p not dividing |K|, W K-invariant,
F = M^K of rank r > 0.  Then (M/pM)^K = F/pF, W = W^K + (1 - e_K) W and (1 - e_K) W is orthogonal to F.  Hence
L_F := L ∩ F = {x in F : x.W^K = 0} has index p^w in F (w = dim W^K), and N_F := lift(W^K) + pF lies in
N = lift(W) + pM = p L^*.  So min L <= min L_F <= gamma_r (det F)^(1/r) p^(2w/r) and
p^2 min L^* <= min N_F <= gamma_r (det F)^(1/r) p^(2(r-w)/r), therefore
        min L * min L^* <= gamma_r^2 det(F)^(2/r) =: B(K)          (independent of p and of W).
A target needs B(K) >= 72 for every such K.  (For K of prime order this is Lemma H of scripts/aut_types72.py.)
The same proof works for every rational isotypic component: for g in K of order m prime to p and e | m put
F_(g,e) = M ∩ ker Phi_e(g); then M_(p) is the direct sum of the F_(g,e) (x) Z_(p), W splits accordingly, and
        min L * min L^* <= gamma_r^2 det(F_(g,e))^(2/r),   r = rank F_(g,e).
An element g with one such bound < 72 is called excluded (for all p not dividing its order): no target with unimodular
overlattice Gamma72 is invariant under g.  All classes of elements g1 (x) g2 of L2(7) x SL2(25) are computed.

This script computes F = Gamma72^K exactly for all products K = H1 x H2 of subgroup classes of L2(7) and SL2(25) and
combines the bound with the composition-factor test of results/g72sub_feasible.txt:  a pair survives for (p, d) if it
is feasible, contains no excluded element of order prime to p, and B(K') >= 72 for every pair K' contained in it
with p not dividing |K'| and nonzero fixed lattice.
Hermite constants: exact for r <= 8 and r = 24, Cohn-Elkies bounds for 9..36, Levenshtein above (table of aut_types72.py).
Output: results/g72sub_fixed.json"""
import sys, os, json, math, re
from fractions import Fraction as Fr
import numpy as np
import cypari2
pari = cypari2.Pari(); pari.allocatemem(10**9, silent=True)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from g72sub_feas import rows
SCR = "/tmp/claude-0/s/163932664219/scratchpad/agentG"
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
CE = {9: 0.05900, 10: 0.05804, 11: 0.05932, 12: 0.06279, 13: 0.06870, 14: 0.07750, 15: 0.08999, 16: 0.10738, 17: 0.13150,
      18: 0.16503, 19: 0.21202, 20: 0.27855, 21: 0.37389, 22: 0.51231, 23: 0.71601, 25: 1.48001, 26: 2.18614, 27: 3.28537,
      28: 5.02059, 29: 7.79782, 30: 12.30390, 31: 19.71397, 32: 32.06222, 33: 52.90924, 34: 88.55925, 35: 150.29783, 36: 258.54994}
EXACT_POW = {1: 1, 2: 4 / 3, 3: 2, 4: 4, 5: 8, 6: 64 / 3, 7: 64, 8: 256}
def gamma_ub(n):
    if n in EXACT_POW: return EXACT_POW[n] ** (1 / n)
    if n == 24: return 4.0
    if n in CE: return 4 * (CE[n] + 1e-5) ** (2 / n)
    j = float(pari.besseljzero(Fr(n, 2), 1))
    lev = 4 * math.exp(2 * (n * math.log(j) - n * math.log(4) - math.lgamma(n / 2 + 1) - (n / 2) * math.log(math.pi)) / n)
    return min(lev, (2 / math.pi) * math.exp((2 / n) * math.lgamma(2 + n / 2)))
T = json.load(open(os.path.join(SCR, "g72_tensor.json"))); D = json.load(open(os.path.join(ROOT, "results", "gamma72_structure.json")))
CG = json.load(open(os.path.join(SCR, "classgens.json"))); CT = json.loads(open(os.path.join(SCR, "contain.json")).read().replace("\\\n", ""))
pm = lambda M: pari.matrix(len(M), len(M[0]), [int(c) for r in M for c in r])
BU = pm(T["BU"]); BUi = BU ** -1; G72 = pm(D["G"]); I6 = np.eye(6, dtype=object); I24 = np.eye(24, dtype=object)
def lift(g1, g2): return BUi * pm(np.kron(np.array(g1, dtype=object), np.array(g2, dtype=object)).tolist()) * BU
L1 = [[lift(g, I24) for g in c["gens"]] for c in CG["L7"]]; L2 = [[lift(I6, g) for g in c["gens"]] for c in CG["S25"]]
Id = pari.matid(72)
def fixed(gens):
    if not gens: return 72, 1, 8
    K = pari.matkerint(pari.matconcat(pari.Col([g - Id for g in gens])))
    r = len(K)
    if r == 0: return 0, 1, None
    Gf = pari.mattranspose(K) * G72 * K
    Gf = pari.qflllgram(Gf, 1); Gf = pari.mattranspose(Gf) * (pari.mattranspose(K) * G72 * K) * Gf
    mn = int(round(float(pari.qfminim(Gf, None, 0, 2)[1]))) if r <= 24 else min(int(Gf[i, i]) for i in range(r))
    return r, int(pari.matdet(Gf)), mn
n1, n2 = len(L1), len(L2); info = {}
for i in range(n1):
    for j in range(n2):
        r, det, mn = fixed(L1[i] + L2[j])
        B = gamma_ub(r) ** 2 * det ** (2.0 / r) if r else None
        info[(i + 1, j + 1)] = {"order": CG["L7"][i]["order"] * CG["S25"][j]["order"], "rank": r, "det": det, "min": mn, "B": B}
# ---- elements
EC = json.load(open(os.path.join(SCR, "elclasses.json")))
E1, E2 = EC["L7"]["classes"], EC["S25"]["classes"]; elems = []; excl = {}
for a_, x in enumerate(E1):
    for b_, y in enumerate(E2):
        g = lift(x["mat"], y["mat"]); m = math.lcm(x["order"], y["order"]); comps = []
        assert g ** m == Id and pari.mattranspose(g) * G72 * g == G72
        for e in [e for e in range(1, m + 1) if m % e == 0]:
            K = pari.matkerint(pari.subst(pari.polcyclo(e), "x", g))
            r = len(K)
            if r == 0: continue
            det = int(pari.matdet(pari.mattranspose(K) * G72 * K))
            comps.append({"e": e, "rank": r, "det": str(pari.factor(det)).replace(" ", ""), "B": gamma_ub(r) ** 2 * det ** (2.0 / r)})
        assert sum(c["rank"] for c in comps) == 72
        bad = min(c["B"] for c in comps) < 72
        elems.append({"c1": a_ + 1, "c2": b_ + 1, "orders": [x["order"], y["order"]], "order": m, "components": comps, "excluded": bad})
        excl[(a_, b_)] = (bad, m)
print("element classes g1 (x) g2: %d, excluded by the isotypic bound: %d" % (len(elems), sum(1 for e in elems if e["excluded"])))
for e in elems:
    print("   orders %2d x %2d (order %3d): %s %s" % (e["orders"][0], e["orders"][1], e["order"], "EXCLUDED" if e["excluded"] else "        ",
          "  ".join("Phi%d: rk %d, %s, B=%.0f" % (c["e"], c["rank"], c["det"], c["B"]) for c in e["components"])))
M1, M2 = EC["L7"]["subgroup_meets"], EC["S25"]["subgroup_meets"]
def has_excluded(i, j, p):
    return any(excl[(a_ - 1, b_ - 1)][0] and excl[(a_ - 1, b_ - 1)][1] % p for a_ in M1[i - 1] for b_ in M2[j - 1])
c1, c2 = CT["L7"], CT["S25"]
R = rows(); names = {(r["i1"], r["i2"]): (r["n1"], r["n2"]) for r in R}; names[(1, 1)] = ("1", "1")
out = {"pairs": [], "survivors": {}, "elements": elems}
for (i, j), v in sorted(info.items()):
    out["pairs"].append(dict(v, i1=i, i2=j, H1=names[(i, j)][0], H2=names[(i, j)][1], det_factored=str(pari.factor(v["det"])).replace(" ", "")))
feas = {(p, d): {(r["i1"], r["i2"]) for r in R if r["p"] == p and d in r["dims"]} | {(1, 1)} for p, d in ((5, 17), (5, 16), (7, 14))}
for (p, d), fs in feas.items():
    surv = []
    for (i, j) in sorted(fs):
        bad = [(a, b) for (a, b), v in info.items() if c1[a - 1][i - 1] and c2[b - 1][j - 1] and v["order"] % p and v["rank"] > 0 and (a, b) != (1, 1) and v["B"] < 72]
        if not bad and not has_excluded(i, j, p): surv.append((i, j))
    out["survivors"]["p%d_d%d" % (p, d)] = [{"i1": i, "i2": j, "group": "%s x %s" % names[(i, j)], "order": info[(i, j)]["order"], "fixed_rank": info[(i, j)]["rank"],
                                              "fixed_det": str(pari.factor(info[(i, j)]["det"])).replace(" ", ""), "fixed_min": info[(i, j)]["min"], "B": info[(i, j)]["B"]} for i, j in surv]
    print("p=%d d=%d: feasible pairs %d, surviving the fixed-lattice bound %d" % (p, d, len(fs), len(surv)))
    for s in out["survivors"]["p%d_d%d" % (p, d)]: print("    %-34s order %4d  fixed rank %2d det %-18s min %s  B = %s" % (s["group"], s["order"], s["fixed_rank"], s["fixed_det"], s["fixed_min"], "%.1f" % s["B"] if s["B"] else "-"))
json.dump(out, open(os.path.join(ROOT, "results", "g72sub_fixed.json"), "w"), indent=0)
