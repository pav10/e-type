"""Route A, A6j: character 4660 of 2x2.M12 (20a + 20b + 12a + 12b) is impossible for the extremal 5-modular n = 64 lattice.

z2 (central) acts as +1 on X = 20a + 12a and -1 on Y = 20b + 12b; glue X|Y has exponent 2, glue inside X (or Y) exponent 8,
no odd glue (gap/a6_m12_glue.g).  The 10s have field Q(sqrt-2), 5 inert, so each 20 and each 12 is 5-adically homogeneous
(unimodular or 5-modular), hence exactly one 12 and one 20 are 5-modular (12+20 = 32).  Cases (up to X <-> Y):
 A1: both 5-modular pieces in X.  L_Y even, det 2^k, k <= 32:  min L_Y <= gamma_32 * 2 < 18.
 A2: 12a and 20b 5-modular.  L_X: det 2^k 5^12, k <= 32; Hermite forces k = 32, so L' = L_X/sqrt2 is integral and
     2-unimodular, min >= 9.  D(L'_20a) = D(L'_12a) as G-modules (2-groups, exponent <= 8, rank <= 12); every layer is a
     subquotient with 10-dim composition factors only, so |D| = 2^h with h in {0,10,20,30}.  L'_20a has det 2^h, min >= 9:
     Hermite in dim 20 forces h = 30, D = (Z/8)^10, so the 12a class would have 2-adic elementary divisors (1,1,8^10) up to
     scaling.  None of the 10 classes of either 12 has this shape.
Hermite bounds: Cohn-Elkies Table 3 centre densities (+1e-5), as in scripts/aut_types.py.
"""
import sys, json
sys.path.insert(0, 'scripts')
import a6_lattice_graph as g
from math import lcm, log2
gam = lambda n, d: 4 * (d + 1e-5) ** (2 / n)
g32, g20 = gam(32, 32.06222), gam(20, 0.27855)
out = {'gamma32_ub': g32, 'gamma20_ub': g20}
out['A1_max_min_LY'] = g32 * 2 ** (32 / 32); assert out['A1_max_min_LY'] < 18
out['A2_max_min_LX_if_k<=31'] = g32 * 5 ** (12 / 32) * 2 ** (31 / 32); assert out['A2_max_min_LX_if_k<=31'] < 18
out['A2_h_lower'] = 20 * log2(9 / g20); assert 20 < out['A2_h_lower'] <= 30
recs = g.load2('research/rank84-rank96/routeA/a6_m12_lattices.jsonl')
pats = {}
for tag in ['m12_35', 'm12_36']:
    for ci, r in enumerate(recs[tag]):
        FN = g.frmat(r['FN']); n = len(FN); d = 1
        for row in FN:
            for x in row: d = lcm(d, x.denominator)
        v = sorted(g.vp(int(x), 2) for x in g.pari.matsnf(g.pari.matrix(n, n, [int(x * d) for row in FN for x in row])))
        pats['%s#%d' % (tag, ci)] = [x - v[0] for x in v]
out['relative_2adic_patterns'] = pats
assert all(p != [0, 0] + [3] * 10 for p in pats.values())
out['verdict'] = '4660 impossible'
json.dump(out, open('results/a6_m12_verdict.json', 'w'), indent=1)
print(json.dumps({k: v for k, v in out.items() if k != 'relative_2adic_patterns'}, indent=1))
