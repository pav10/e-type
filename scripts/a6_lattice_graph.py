"""Route A, A6: evaluate the lattice-graph bound (Theorem G) on GAP exports (gap/a6_lattice_graph.g, LGExport).

For an H-invariant lattice N in an absolutely irreducible multiplicity-one component V_S (form F), L_S = L cap V_S must
be (N, lambda F) for some rational lambda with the admissible p-adic valuations, and M' = L^# cap V_S is N away from 5
and lambda^-1 N^# at 5.  The component survives only if some admissible lambda gives
    lambda F even integral on N,  lambda * min_F(N) >= 18,  lambda * min_F(M') >= 18/5.
A component (hence the character) is killed when no invariant N survives.  Kill certificates are exhibited vectors,
verified in exact integer arithmetic.
"""
import json, sys, itertools
from fractions import Fraction as Fr
import cypari2
pari = cypari2.Pari(); pari.allocatemem(2*10**9)

def frmat(M):
    return [[Fr(str(x)) for x in r] for r in M]

def matmul(A, B):
    return [[sum(A[i][k]*B[k][j] for k in range(len(B))) for j in range(len(B[0]))] for i in range(len(A))]

def tr(A): return [list(r) for r in zip(*A)]

def exact_min(G):
    """min of the rational Gram G, with a witness vector (exactly checked).  Content removed and LLL-reduced first."""
    from math import lcm, gcd
    d = 1
    for r in G:
        for x in r: d = lcm(d, x.denominator)
    Gi = [[int(x*d) for x in r] for r in G]
    g = 0
    for r in Gi:
        for x in r: g = gcd(g, x)
    Gi = [[x // g for x in r] for r in Gi]
    n = len(Gi)
    M = pari.matrix(n, n, [x for r in Gi for x in r])
    U = pari.qflllgram(M)
    M2 = pari.mattranspose(U) * M * U
    res = pari.qfminim(M2, None, 1, 0)
    m = int(res[1]); C = res[2]
    w = [int(C[i, 0]) for i in range(n)]
    v = [int(sum(U[i, j] * w[j] for j in range(n))) for i in range(n)]
    nn = sum(v[i]*Gi[i][j]*v[j] for i in range(n) for j in range(n))
    assert nn == m
    return Fr(m * g, d), v

def evaluate(rec):
    FN = frmat(rec['FN']); n = len(FN)
    mN, _ = exact_min(FN)
    rng = {p: (lo, hi) for p, lo, hi in rec['rng']}
    rng = {p: (int(lo), int(hi)) for p, (lo, hi) in rng.items()}
    Mmin = {}
    for v5, B in rec['Mp']:
        B = [r for r in frmat(B) if any(r)]; assert len(B) == n
        Mmin[v5] = exact_min(matmul(matmul(B, FN), tr(B)))[0]
    ps = sorted(rng)
    survivors = []
    for vals in itertools.product(*[range(rng[p][0], rng[p][1]+1) for p in ps]):
        lam = Fr(1)
        for p, v in zip(ps, vals): lam *= Fr(p)**v
        v5 = (e, dict(zip(ps, vals))[5])
        if v5 not in Mmin: continue
        if any((lam*FN[i][j]).denominator != 1 for i in range(n) for j in range(n)): continue
        if any((lam*FN[i][i]) % 2 for i in range(n)): continue
        if lam*mN >= 18 and lam*Mmin[v5] >= Fr(18, 5):
            survivors.append((str(lam), str(lam*mN), str(lam*Mmin[v5])))
    return mN, Mmin, survivors

def main_old():
    out = {}
    for line in open(sys.argv[1]):
        import re
        rec = json.loads(re.sub(r'(-?\d+/\d+)', r'"\1"', line))
        mN, Mmin, surv = evaluate(rec)
        out.setdefault(rec['tag'], []).append(surv)
        print(rec['tag'], 'minF(N) =', mN, ' rng', rec['rng'], ' survivors:', surv[:3], flush=True)
    for tag, L in out.items():
        print('==', tag, ':', len(L), 'invariant lattices,', sum(1 for s in L if s), 'admissible ->',
              'KILLED' if not any(L) else 'not killed')

# ---- c-independent records (LGExport2) ----
import re as _re
def load2(path):
    import gzip
    recs = {}
    for line in (gzip.open(path, 'rt') if path.endswith('.gz') else open(path)):
        r = json.loads(_re.sub(r'(-?\d+/\d+)', r'"\1"', line))
        recs.setdefault(r['tag'], []).append(r)
    return recs

def vp(n, p):
    k = 0
    while n % p == 0: n //= p; k += 1
    return k

_cache = {}
def minima(rec):
    key = id(rec)
    if key not in _cache:
        FN = frmat(rec['FN']); n = len(FN)
        mN, wN = exact_min(FN)
        Mm = {}
        for ent in rec['Mp']:
            e, v5, B = ent if len(ent) == 3 else (0,) + tuple(ent)
            B = [r for r in frmat(B) if any(r)]; assert len(B) == n
            Mm[(int(e), int(v5))] = exact_min(matmul(matmul(B, FN), tr(B)))[0]
        _cache[key] = (FN, mN, Mm)
    return _cache[key]

def lattice_survives(rec, c):
    """True iff some admissible lambda satisfies all conditions of Theorem G.  For e = v_5(c) > 0 the dual condition
    is applied to L_S + 5^e L_S^# (contained in L^# cap V_S), and v_5(lambda) <= 1 + e + v_5(FN^-1)."""
    FN, mN, Mm = minima(rec); n = len(FN)
    e = vp(c, 5)
    if not any(k[0] == e for k in Mm): raise ValueError('no export for e=%d' % e)
    rng = {}
    for p, a, b in rec['vs']:
        p, a, b = int(p), int(a), int(b)
        rng[p] = (-a, 1 + e + b) if p == 5 else (-a, vp(c, p) + b)
    ps = sorted(rng)
    if any(rng[p][0] > rng[p][1] for p in ps): return False, 'empty p-adic range at ' + str([p for p in ps if rng[p][0] > rng[p][1]])
    for vals in itertools.product(*[range(rng[p][0], rng[p][1] + 1) for p in ps]):
        lam = Fr(1)
        for p, v in zip(ps, vals): lam *= Fr(p) ** v
        v5 = (e, dict(zip(ps, vals))[5])
        if any((lam * x).denominator != 1 for r in FN for x in r): continue
        if any((lam * FN[i][i]) % 2 for i in range(n)): continue
        if lam * mN >= 18 and lam * Mm[v5] >= Fr(18, 5):
            return True, 'lambda=%s min=%s minM\'=%s' % (lam, lam * mN, lam * Mm[v5])
    return False, 'no admissible lambda meets the minima'


def run_family(lat_path, c_path, prefix, out_json):
    """Evaluate Theorem G for every character (lines idx|cons|c's|degrees|multiplicities) of a family."""
    import ast
    recs = load2(lat_path); res = {}
    for line in open(c_path):
        idx, cons, cs, degs, mults = line.strip().split('|')
        cons, cs, degs, mults = map(ast.literal_eval, (cons, cs, degs, mults))
        verdict = []
        for k, c, d, m in zip(cons, cs, degs, mults):
            tag = prefix + str(k)
            if m != 1 or tag not in recs or vp(c, 5) > 1: continue
            surv = [lattice_survives(r, c) for r in recs[tag]]
            killed = not any(s for s, _ in surv)
            verdict.append([k, d, c, len(surv), 'KILL' if killed else 'alive',
                            sorted(set(w for s, w in surv if not s)) if killed else [w for s, w in surv if s][:1]])
        res[int(idx)] = verdict
    dead = sorted(i for i, v in res.items() if any(x[4] == 'KILL' for x in v))
    print('killed', len(dead), 'of', len(res))
    for i in sorted(set(res) - set(dead)): print('  alive', i, [(v[0], v[1], v[2]) for v in res[i]])
    json.dump({'killed': dead, 'verdicts': {str(k): v for k, v in res.items()}}, open(out_json, 'w'), indent=0)
    return dead

if __name__ == '__main__':
    if sys.argv[1] == '--u42':
        R = 'research/rank84-rank96/routeA/'
        run_family(R + 'a6_u42_lattices.jsonl.gz', R + 'a6_u42_c.txt', 'u42_', 'results/a6_u42_verdict.json')
    elif sys.argv[1] == '--e2':
        R = 'research/rank84-rank96/routeA/'
        run_family(R + 'a6_e2_lattices.jsonl.gz', R + 'a6_e2_c.txt', 'e2_', 'results/a6_e2_verdict.json')
    elif sys.argv[1] == '--d10':
        R = 'research/rank84-rank96/routeA/'
        run_family(R + 'a6_d10_lattices.jsonl.gz', R + 'a6_d10_c.txt', 'd10_', 'results/a6_d10_verdict.json')
    elif sys.argv[1] == '--m12':
        R = 'research/rank84-rank96/routeA/'
        run_family(R + 'a6_m12_lattices.jsonl', R + 'a6_m12_c.txt', 'm12_', 'results/a6_m12_thmG.json')
    else:
        main_old()
