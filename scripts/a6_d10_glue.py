"""Route A, A6: coupled local gluing test for the 30 D10 characters (2-, 3-adic type argument; 5-adic factor-level
conditions 5D <= E_i <= D[5], eps_i <= gamma <= sum_{j!=i} eps_j, dim count, 0 <= Br(L^#/L) <= 2).  Run after
gap/a6_d10_glue5.g and scripts/a6_d10_adm.py."""
import json, ast, itertools, sys
from fractions import Fraction as Fr
sys.argv=['x']
exec(open('/home/user/e-type/scripts/a6_lattice_graph.py').read().replace("if __name__ == '__main__':", "if False:"))
R='/home/user/e-type/research/rank84-rank96/routeA/'
recs = load2(R+'a6_d10_lattices.jsonl.gz')
adm = json.load(open(R + 'a6_d10_adm.json'))
xy = {}
for line in open(R + 'a6_d10_xy.txt'):
    k, j, v5, f11, X, Y = line.strip().split('|')
    k, j, v5 = int(k), int(j), int(v5)
    assert Fr(f11) == frmat(recs['d10_%d' % k][j]['FN'])[0][0], (k, j)
    xy[(k, j, v5)] = (tuple(ast.literal_eval(X)), tuple(ast.literal_eval(Y)))
DUAL = {1:1, 2:2, 3:4, 4:3, 5:6, 6:5, 7:7, 8:8}
def vp5(s):
    q = Fr(s); n, d = q.numerator, q.denominator; return vp(n, 5) - vp(d, 5)
def choices(k, c):
    """distinct 5-adic data (X, Y, 2-adic rank, 3-adic rank) over admissible pairs"""
    out = set()
    for j, lam, inv in adm['%d_%d' % (k, c)]:
        X, Y = xy[(k, j, vp5(lam))]
        out.add((X, Y, len(inv['2']) > 0, len(inv['3']) > 0))
    return out
def subsets_between(Y, X):
    rest = [t for t in X if t not in Y]
    for r in range(len(rest) + 1):
        for s in itertools.combinations(rest, r): yield tuple(sorted(Y + s))
def feasible(comp):
    """comp: list of (X, Y). Factor-level 5-adic gluing test. Returns a witness or None."""
    tot = sum(len(X) + len(Y) for X, Y in comp) * 4   # dim D = dim D/5D + dim 5D
    if (tot - 32) % 8: return None
    g = (tot - 32) // 8            # number of 4-dim factors in Gamma
    if g < 0: return None
    for eps in itertools.product(*[list(subsets_between(Y, tuple(sorted(DUAL[t] for t in X)))) for X, Y in comp]):   # 5D <= E <= D[5] = (D/5D)^*
        # gamma (multiset) must contain each eps_i and be contained in sum_{j != i} eps_j; minimal choice = union
        from collections import Counter
        need = Counter()
        for e in eps:
            for t, m in Counter(e).items(): need[t] = max(need[t], m)
        if sum(need.values()) > g: continue
        ok = True
        for i in range(len(comp)):
            others = Counter()
            for j, e in enumerate(eps):
                if j != i: others.update(e)
            if any(need[t] > others[t] for t in need): ok = False; break
        if not ok: continue
        # gamma = need + extra factors (bounded by min over i of others); try all extras of right size
        cap = None
        for i in range(len(comp)):
            others = Counter()
            for j, e in enumerate(eps):
                if j != i: others.update(e)
            cap = others if cap is None else (cap & others)
        extra_pool = [t for t in cap for _ in range(cap[t] - need[t])]
        for ex in set(itertools.combinations(sorted(extra_pool), g - sum(need.values()))):
            gam = need + Counter(ex)
            br = Counter()
            for X, Y in comp: br.update(X); br.update(Y)
            for t, m in gam.items(): br[t] -= m; br[DUAL[t]] -= m
            if all(0 <= br[t] <= 2 for t in range(1, 9)) and sum(br.values()) == 8:
                return dict(eps=eps, gamma=dict(gam), brD=dict(br))
    return None
alive = []
for line in open(R+'a6_d10_c.txt'):
    idx, cons, cs, degs, mults = line.strip().split('|')
    cons, cs = ast.literal_eval(cons), ast.literal_eval(cs)
    opts = [choices(k, c) for k, c in zip(cons, cs)]
    wit = None
    for combo in itertools.product(*opts):
        # 2-adic: mod-2 types; 3-adic: all mod-3 types distinct -> must be unimodular at 3
        if any(t[3] for t in combo): continue
        T2 = {67:'A', 68:'A', 26:'A', 27:'A', 69:'B', 70:'B', 103:'C', 105:'C', 104:'D', 106:'D', 107:'E'}
        glued2 = [T2[k] for k, t in zip(cons, combo) if t[2]]
        from collections import Counter
        C2 = Counter(glued2)
        if any(m == 1 for m in C2.values()): continue     # a type occurring once cannot be glued
        w = feasible([(t[0], t[1]) for t in combo])
        if w: wit = (combo, w); break
    print(idx, cons, 'ALIVE' if wit else 'KILLED', (wit[1] if wit else ''), flush=True)
    if wit: alive.append(int(idx))
print('alive', len(alive), alive)
