"""Route A, A6: admissible (N, lambda) per D10 constituent (Theorem G-prime) with local Smith invariants."""
import sys, itertools, json, ast
sys.argv=['x']
exec(open('/home/user/e-type/scripts/a6_lattice_graph.py').read().replace("if __name__ == '__main__':", "if False:"))
R='/home/user/e-type/research/rank84-rank96/routeA/'
recs = load2(R+'a6_d10_lattices.jsonl.gz')
def admissible(rec, c):
    FN, mN, Mm = minima(rec); n = len(FN); e = vp(c, 5); out=[]
    rng = {}
    for p, a, b in rec['vs']:
        p, a, b = int(p), int(a), int(b)
        rng[p] = (-a, 1 + e + b) if p == 5 else (-a, vp(c, p) + b)
    ps = sorted(rng)
    for vals in itertools.product(*[range(rng[p][0], rng[p][1] + 1) for p in ps]):
        lam = Fr(1)
        for p, v in zip(ps, vals): lam *= Fr(p) ** v
        v5 = (e, dict(zip(ps, vals))[5])
        if any((lam * x).denominator != 1 for r in FN for x in r): continue
        if any((lam * FN[i][i]) % 2 for i in range(n)): continue
        if lam * mN >= 18 and lam * Mm[v5] >= Fr(18, 5):
            G = [[int(lam*x) for x in r] for r in FN]
            snf = [int(x) for x in pari.matsnf(pari.matrix(n, n, [x for r in G for x in r]))]
            inv = {p: sorted([vp(x, p) for x in snf if x % p == 0], reverse=True) for p in (2, 3, 5)}
            out.append((str(lam), inv))
    return out
res = {}
for line in open(R+'a6_d10_c.txt'):
    idx, cons, cs, degs, mults = line.strip().split('|')
    for k, c in zip(ast.literal_eval(cons), ast.literal_eval(cs)):
        key = '%d_%d' % (k, c)
        if key in res: continue
        res[key] = [[j] + list(a) for j, r in enumerate(recs['d10_%d' % k]) for a in admissible(r, c)]
        print(key, len(res[key]), 'admissible; local invariant types:', sorted(set(json.dumps(a[2], sort_keys=True) for a in res[key])), flush=True)
json.dump(res, open(R + 'a6_d10_adm.json', 'w'))
