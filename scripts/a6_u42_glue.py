"""Route A, A6d: coupled 2-/3-adic gluing test for the 8 (3xU4(2)):2 survivors (20+15+15+10+2x2).
Run after gap/a6_u42_glue.g.  For each admissible tuple of (N_i, lambda_i) of the 20, 15, 15 (Theorem G), the
Brauer characters of D_{i,p} (p = 2, 3) are known exactly; for the 10 (irr 7/8) and the isotypic 2x2 (irr 3) they are
unknown but bounded by v_p(c) * Br(psi mod p).  A Lagrangian Gamma_p with Gamma_p cap D_i = 0 and pi_i(Gamma_p) = D_i
needs, for every Brauer type t:  sum_i B_i[t] even (Br Gamma + Br Gamma^* = sum, all types self-dual) and
2 B_i[t] <= sum_j B_j[t] (D_i is a quotient of Gamma, Gamma embeds in (+)_{j != i} D_j)."""
import sys, ast, itertools, json
from collections import Counter
sys.argv = ['x']
exec(open('/home/user/e-type/scripts/a6_lattice_graph.py').read().replace("if __name__ == '__main__':", "if False:"))
R = 'research/rank84-rank96/routeA/'
recs = load2(R + 'a6_u42g_lattices.jsonl.gz')
lay = {}
for line in open(R + 'a6_u42g_layers.txt'):
    k, j, p, v, f11, B = line.strip().split('|')
    k, j, p, v = int(k), int(j), int(p), int(v)
    assert Fr(f11) == frmat(recs['u42_%d' % k][j]['FN'])[0][0]
    lay[(k, j, p, v)] = Counter(ast.literal_eval(B))
BRAUER = {2: {7: [7, 9], 8: [7, 8], 3: [7]}, 3: {7: [3, 4], 8: [3, 4], 3: [1, 2]}}
def vpq(q, p):
    q = Fr(q); return vp(q.numerator, p) - vp(q.denominator, p)
def admissible(rec, c):
    FN, mN, Mm = minima(rec); n = len(FN); out = []
    rng = {}
    for p, a, b in rec['vs']:
        p, a, b = int(p), int(a), int(b)
        rng[p] = (-a, 1 + b) if p == 5 else (-a, vp(c, p) + b)
    ps = sorted(rng)
    for vals in itertools.product(*[range(rng[p][0], rng[p][1] + 1) for p in ps]):
        lam = Fr(1)
        for p, v in zip(ps, vals): lam *= Fr(p) ** v
        v5 = (0, dict(zip(ps, vals))[5])
        if any((lam * x).denominator != 1 for r in FN for x in r): continue
        if any((lam * FN[i][i]) % 2 for i in range(n)): continue
        if lam * mN >= 18 and lam * Mm[v5] >= Fr(18, 5): out.append(lam)
    return out
def type_ok(known, unknown_bounds):
    """known: list of ints, unknown_bounds: list of ints. exists x_j in [0, u_j]: sum even and 2*max <= sum."""
    for xs in itertools.product(*[range(u + 1) for u in unknown_bounds]):
        allv = list(known) + list(xs); S = sum(allv)
        if S % 2 == 0 and all(2 * x <= S for x in allv): return True
    return False
def prime_ok(p, Bknown, unk):
    types = set()
    for B in Bknown: types |= set(B)
    for k, e, mult in unk: types |= set(BRAUER[p][k])
    for t in types:
        bounds = [e * mult * BRAUER[p][k].count(t) for k, e, mult in unk]
        if not type_ok([B[t] for B in Bknown], bounds): return False, t
    return True, None
res = {}
for line in open(R + 'a6_u42_c.txt'):
    idx, cons, cs, degs, mults = line.strip().split('|')
    idx = int(idx)
    if idx not in (403, 415, 543, 555, 938, 950, 1078, 1090): continue
    cons, cs, mults = ast.literal_eval(cons), ast.literal_eval(cs), ast.literal_eval(mults)
    known = [(k, c) for k, c, m in zip(cons, cs, mults) if k in (10, 11, 12, 13, 15, 16)]
    unk = [(k, c, m) for k, c, m in zip(cons, cs, mults) if k in (3, 7, 8)]
    opts = []
    for k, c in known:
        o = []
        for j, rec in enumerate(recs['u42_%d' % k]):
            for lam in admissible(rec, c):
                o.append((k, j, str(lam), lay[(k, j, 2, vpq(lam, 2))], lay[(k, j, 3, vpq(lam, 3))]))
        opts.append(o)
    nt = 0; good = []; why = Counter()
    for tup in itertools.product(*opts):
        nt += 1; ok = True
        for p, ix in ((2, 3), (3, 4)):
            r, t = prime_ok(p, [x[ix] for x in tup], [(k, vp(c, p), m) for k, c, m in unk])
            if not r: ok = False; why[(p, t)] += 1; break
        if ok: good.append([(x[0], x[1], x[2], dict(x[3]), dict(x[4])) for x in tup])
    print(idx, cons, 'admissible per known component', [len(o) for o in opts], 'tuples', nt, 'locally glueable', len(good), 'failures by (p, type):', dict(why))
    if good: print('   e.g.', good[0])
    res[idx] = {'tuples': nt, 'good': good, 'why': {str(k): v for k, v in why.items()}}
json.dump(res, open('results/a6_u42_glue.json', 'w'), indent=0)
print('alive:', [i for i in res if res[i]['good']])
