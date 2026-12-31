"""Route A, A6f: 2/3-adic glue test for character 4521 = 24 + 25 of 2.(A6xA6).2^2.

Theory (results/a6_lattice_graph.md, section A6f):
 * 24 mod 5 and 25 mod 5 are irreducible (one 5-adic lattice class) and distinct (they differ on 5-regular classes),
   so there is no 5-glue; det = 5^32 then forces D_5 = (Z/5)^32 on one component (A) and D_5 = 0 on the other (B),
   and the dual condition is exact: L^# cap V_A = L_A + (L_A^#)_5 must have min >= 18/5.
 * at p = 2, 3 the glue is Lagrangian with trivial intersections, i.e. the graph of a G-isomorphism
   D_{A,p} -> D_{B,p} that negates the discriminant form (quadratic at 2).
 * twisting the whole lattice by eps (25 = 24 x eps) swaps 24 and 25, so WLOG A carries 24 and B carries 25;
   the 25-lattices are the 24-lattices with action eps*rho.
Elimination (all exact):
 (2) one 2-adic class, so D_{i,2} = N/2^k N; Hom_G(N/4N, N^eps/4N) contains no map invertible mod 2 (computed below),
     hence the 2-adic depth k is <= 1 on both components;
 (3) if D_{i,3} has 32 cyclic factors then N <= 3N^# locally and D_3/3D_3 = N^#/3N^#, the mod-3 reduction of another
     lattice class; gap/a6_a6a6_mod3.g shows that no class reduces to an eps-twist of any class, so D_{A,3} = 0;
 (4) every Theorem-G-admissible configuration with 2-depth <= 1 has 3 | all elementary divisors (32 cyclic 3-factors),
     and every 3-unimodular one has 2-depth >= 3.  Hence no lattice: 4521 is impossible.
"""
import sys, json, itertools
from fractions import Fraction as Fr
from collections import Counter
sys.argv = sys.argv[:1] + ['x']
exec(open('scripts/a6_lattice_graph.py').read().replace("if __name__ == '__main__':", "if False:"))
pari.allocatemem(6 * 10**9)
R = 'research/rank84-rank96/routeA/'
import gzip
mods = [json.loads(l) for l in gzip.open(R + 'a6_a6a6_mods.jsonl.gz', 'rt')]

def vpi(x, p):
    k = 0
    while x % p == 0: x //= p; k += 1
    return k

def PM(A): n = len(A); m = len(A[0]); return pari.matrix(n, m, [x for r in A for x in r])

def overlat(G, keep):
    n = len(G); Gm = PM(G); Gi = pari.matsolve(Gm, pari.matid(n))
    den = int(pari.denominator(Gi)); u = den
    for p in keep: u //= p ** vpi(u, p)
    B = pari.mathnf(pari.concat(pari.matid(n), Gi * u) * den) / den
    GB = B.mattranspose() * Gm * B
    return [[Fr(str(GB[i, j])) for j in range(n)] for i in range(n)]

def mn(G): return exact_min([[Fr(x) for x in r] for r in G])[0]

def candidates():
    out = []
    for li, r in enumerate(mods):
        FN = [[Fr(x) for x in row] for row in r['FN']]; n = len(FN)
        vs = {}
        for p in (2, 3, 5):
            a = min(vp(x, p) for row in FN for x in row if x)
            Fi = pari.matsolve(PM([[str(x) for x in row] for row in FN]), pari.matid(n))
            b = min(vp(Fr(str(Fi[i, j])), p) for i in range(n) for j in range(n) if Fi[i, j] != 0)
            vs[p] = (-a, 3 + b)
        for vals in itertools.product(*[range(vs[p][0], vs[p][1] + 1) for p in (2, 3, 5)]):
            lam = Fr(2) ** vals[0] * Fr(3) ** vals[1] * Fr(5) ** vals[2]
            G = [[lam * x for x in row] for row in FN]
            if any(x.denominator != 1 for row in G for x in row) or any(G[i][i] % 2 for i in range(n)): continue
            G = [[int(x) for x in row] for row in G]
            sn = [int(x) for x in pari.matsnf(PM(G)) if int(x) != 1]
            d5 = sum(vpi(x, 5) for x in sn)
            if d5 not in (0, 32) or any(vpi(x, 5) > 1 for x in sn): continue
            m = mn(G)
            if m < 18: continue
            if d5 == 32 and mn(overlat(G, [5])) < Fr(18, 5): continue
            out.append(dict(li=li, lam=lam, G=G, d5=d5, sig=tuple(sorted(Counter(x // 5 ** vpi(x, 5) for x in sn).items()))))
    return out

def hom_test(A, B, p):
    """True iff some G-iso N_A/p^k -> N_B/p^k (B twisted by eps) negates the discriminant form."""
    k = vpi(max(dict(A['sig'])), p); q = p ** k; n = 32
    key = (A['li'], B['li'], q)
    if key not in HOM: HOM[key] = hom_gens(A['li'], B['li'], q)
    gens = HOM[key]
    UA = [[x // q for x in r] for r in A['G']]; UB = [[x // q for x in r] for r in B['G']]
    return form_test(gens, UA, UB, A['G'], B['G'], p, q, n)

HOM = {}
def hom_gens(la, lb, q):
    n = 32
    MA = mods[la]['gens']; MB = mods[lb]['gens']; eps = mods[0]['eps']
    rows = []
    # unknown T (n x n), vec by rows: (MA T)_{ij} = sum_l MA_il T_lj ; (T MB)_{ij} = sum_l T_il MB_lj
    for g in range(len(MA)):
        a = [[int(Fr(x)) for x in r] for r in MA[g]]; b = [[int(Fr(x)) for x in r] for r in MB[g]]; e = eps[g]
        for i in range(n):
            for j in range(n):
                row = [0] * (n * n)
                for l in range(n):
                    row[l * n + j] += a[i][l]
                    row[i * n + l] -= e * b[l][j]
                rows.append(row)
    K = pari.matkermod(PM(rows), q)
    return [[[int(K[r * n + c, t]) % q for c in range(n)] for r in range(n)] for t in range(int(pari.matsize(K)[1]))]

def form_test(gens, UA, UB, GA, GB, p, q, n):
    A = {'G': GA}; B = {'G': GB}
    assert all(x % q == 0 for r in A['G'] for x in r) and all(x % q == 0 for r in B['G'] for x in r)
    UBm = PM(UB); UAm = PM(UA)
    found = False; tried = 0
    if len(gens) == 0: return False, 0, 0
    if len(gens) == 1:
        # cyclic Hom: T = u T0; invertibility needs T0 invertible mod p, then -U_A = u^2 T0 U_B T0^t
        T0 = PM(gens[0])
        if int(pari.matdet(T0)) % p == 0: return False, 1, 0
        S0 = T0 * UBm * T0.mattranspose()
        mod = 2 * q if p == 2 else q
        for u in range(1, mod, 1):
            if u % p == 0: continue
            S = S0 * (u * u) + UAm
            if all(int(S[i, j]) % q == 0 for i in range(n) for j in range(n)) and (p != 2 or all(int(S[i, i]) % (2 * q) == 0 for i in range(n))):
                return True, 1, u
            if u > 4 * q: break
        return False, 1, mod
    if q ** len(gens) > 200000: return None, len(gens), 0
    for cs in itertools.product(range(q), repeat=len(gens)):
        T = PM([[sum(c * g[r][s] for c, g in zip(cs, gens)) % q for s in range(n)] for r in range(n)])
        tried += 1
        if int(pari.matdet(T)) % p == 0: continue
        S = T * UBm * T.mattranspose() + UAm
        if any(int(S[i, j]) % q for i in range(n) for j in range(n)): continue
        if p == 2 and any(int(S[i, i]) % (2 * q) for i in range(n)): continue
        found = True; break
    return found, len(gens), tried

if __name__ == '__main__':
    import pickle, os, ast
    cp = '/tmp/claude-0/s/163932664219/scratchpad/a6/cands.pkl'
    if os.path.exists(cp): C = pickle.load(open(cp, 'rb'))
    else: C = candidates(); pickle.dump(C, open(cp, 'wb'))
    A_ = [c for c in C if c['d5'] == 32]; B_ = [c for c in C if c['d5'] == 0]
    print('Theorem-G-admissible configurations with exact dual condition: A', len(A_), 'B', len(B_))
    # (2) 2-adic depth: Hom mod 4 between the unique 2-adic class and its eps-twist
    g4 = hom_gens(0, 0, 4)
    red = [PM([[x % 2 for x in r] for r in g]) for g in g4]
    iso4 = any(int(pari.matdet(sum((c * g for c, g in zip(cs, red)), PM([[0] * 32 for _ in range(32)])))) % 2
               for cs in itertools.product(range(2), repeat=len(red)) if any(cs))
    print('Hom_G(N/4N, N^eps/4N): %d generators, invertible element: %s' % (len(g4), iso4))
    assert not iso4
    # (3) mod-3 table from GAP
    txt = open('results/a6_a6a6_mod3.txt').read()
    tw = ast.literal_eval(txt.split('twisted_iso_table := ')[1].split(';')[0].replace('false', 'False').replace('true', 'True'))
    print('mod-3: some class reduces to an eps-twisted class:', any(any(r) for r in tw))
    assert not any(any(r) for r in tw)
    # (4) combine
    d2 = lambda c: max(vpi(m, 2) for m, _ in c['sig']); full3 = lambda c: all(m % 3 == 0 for m, _ in c['sig'])
    triv3 = lambda c: all(m % 3 for m, _ in c['sig'])
    surv = [c for c in C if d2(c) <= 1]
    assert all(full3(c) for c in surv), 'a 2-depth<=1 configuration without 32 cyclic 3-factors'
    print('2-depth <= 1:', len(surv), 'configurations, all with 32 cyclic 3-factors -> killed by (3)')
    t3 = [c for c in C if triv3(c)]
    print('3-unimodular:', len(t3), 'configurations, min 2-depth', min(d2(c) for c in t3), '-> killed by (2)')
    assert all(d2(c) >= 2 for c in t3)
    mixed = [c for c in C if not triv3(c) and not full3(c)]
    assert all(d2(c) >= 2 for c in mixed)
    print('other (3-part with < 32 cyclic factors):', len(mixed), 'all with 2-depth >= 2 -> killed by (2)')
    json.dump({'character': 4521, 'killed': True, 'configs': len(C), 'two_depth_le1': len(surv), 'three_unimodular': len(t3),
               'other': len(mixed)}, open('results/a6_a6a6_verdict.json', 'w'), indent=1)
    print('2-depth >= 2:', len(C) - len(surv), 'configurations -> killed by (2);  total', len(C))
    print('4521 killed')
