"""Local (2-adic) enumeration of Q sides for t = 6  (PLAN_stage3 §5h).

The 2-glue signature (sigscreen.py) of L_Q = A6⊗W + X'⊗M depends only on (M⊗Z_2, β, W⊗Z_2) and the S4 class.
Every 2-adic type is realised by a global Gram with that completion, so it suffices to run over
  * (√2M, γ = 2β) block-diagonal 2-adic Jordan forms of rank 6, scales 2^0..2^4  (exp D(√2M) <= 2^4),
    blocks 2^a<u> (u = 1,3,5,7), 2^a H, 2^a A  (H = [[0,1],[1,0]], A = [[2,1],[1,2]]);  redundant forms are harmless;
  * W = 2M + T with T ⊂ rad(γ mod 2) (equivalent to β(W, M) ⊂ Z), dim T = 6 - k;
with filters: exp D(W) <= 2^5 (2^3 if k = 0), L_Q even, (log2|D_Q|_2, ords) one of the L_P patterns (either S4 class).
No minimum condition: the result is a superset of all global L_Q.
Stage 1 (this file, --collect): candidates -> data_assembly/loc_cands.json, deduplicated by the exact D(L_Q)_2 Gram
invariant (SNF ords + q-values histogram per class).  Stage 2 (--sig): signatures via sigscreen.Q_job, compare with
the 34 P classes.
Usage: python3 locenum.py --collect [workers] ; python3 locenum.py --sig [workers]"""
import sys, os, json, itertools, collections, time, hashlib
import numpy as np
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, f'{HERE}/../psl2-7-operator')
OUT = f'{HERE}/data_assembly'

def blocks_at(a):
    s = 2**a
    return [('u', u, [[s*u]]) for u in (1, 3, 5, 7)] + [('H', 0, [[0, s], [s, 0]]), ('A', 0, [[2*s, s], [s, 2*s]])]

def forms():
    """all block-diagonal Grams (as tuples of (a, block)) of rank 6, scales 0..4; multisets per scale"""
    opts = []
    for a in range(5):
        for b in blocks_at(a): opts.append((a, b))
    out = []
    def rec(start, rank, cur):
        if rank == 6: out.append(list(cur)); return
        for i in range(start, len(opts)):
            r = len(opts[i][1][2])
            if rank + r <= 6: cur.append(opts[i]); rec(i, rank + r, cur); cur.pop()
    rec(0, 0, [])
    return out

def gram_of(form):
    G = np.zeros((6, 6), dtype=np.int64); p = 0
    for a, (t, u, B) in form:
        r = len(B); G[p:p+r, p:p+r] = B; p += r
    return G

def subspaces_of(basis_rows, dim):
    """all dim-subspaces of the F_2-span of basis_rows (list of 6-bit int masks, independent), as lists of masks"""
    n = len(basis_rows); out = []
    for piv in itertools.combinations(range(n), dim):
        free = [(i, j) for i in range(dim) for j in range(n) if j > piv[i] and j not in piv]
        for bits in itertools.product((0, 1), repeat=len(free)):
            coef = [1 << piv[i] for i in range(dim)]
            for (i, j), b in zip(free, bits):
                if b: coef[i] |= 1 << j
            rows = []
            for c in coef:
                m = 0
                for j in range(n):
                    if (c >> j) & 1: m ^= basis_rows[j]
                rows.append(m)
            out.append(rows)
    return out

_C = {}
def ctx():
    if _C: return _C
    from stage3 import pari, lp
    import glue2 as g2
    pari.allocatemem(10**9)
    gens = (lp.Pg, lp.Yg, lp.Wg); Xps = []
    for cls in g2.s4_classes():
        perm = g2.point_action(cls); Xps.append(g2.xprime([g2.rho6(perm(g)) for g in gens]))
    pats = set()
    for i in (4, 5):
        for c in json.load(open(f'{HERE}/../psl2-7-operator/data_stage3/k0_{i}.json'))['candidates']:
            o = c['ords']; o = collections.Counter(o) if isinstance(o, list) else {int(a): b for a, b in o.items()}
            pats.add((c['log2D'], tuple(sorted(o.items()))))
    _C.update(pari=pari, g2=g2, Xps=Xps, A6=g2.A7m(g2.A6G), pats=pats)
    return _C

def v2exp(G):
    """max 2-adic valuation among elementary divisors"""
    c = ctx(); m = 0
    for x in c['pari'].matsnf(G):
        x = int(x); v = 0
        while x and x % 2 == 0: x //= 2; v += 1
        m = max(m, v)
    return m

def ords2(G):
    c = ctx(); cnt = collections.Counter(); l = 0
    for x in c['pari'].matsnf(G):
        x = int(x); v = 0
        while x % 2 == 0: x //= 2; v += 1
        if v: cnt[v] += 1; l += v
    return l, tuple(sorted(cnt.items()))

def job(fi):
    c = ctx(); pari = c['pari']; g2 = c['g2']
    form = FORMS[fi]; G2 = gram_of(form)
    G2p = pari.matrix(6, 6, [int(x) for x in G2.flatten()]); GM = G2p/2
    rad = [1 << i for i in range(6) if not (G2[i] % 2).any()]          # block-diagonal: radical is coordinate span
    # (a coordinate is in the radical iff its whole row is even; true for scale >= 1 blocks)
    stats = collections.Counter(); res = []
    for dimT in range(len(rad) + 1):
        k = 6 - dimT
        for T in subspaces_of(rad, dimT):
            gens = pari.matconcat([2*pari.matid(6)] + [pari.matrix(6, 1, [(r >> j) & 1 for j in range(6)]) for r in T])
            Wb = pari.mathnf(gens)
            GW = Wb.mattranspose()*GM*Wb
            if pari.denominator(GW) != 1: stats['W not integral'] += 1; continue
            if v2exp(GW) > (5 if k else 3): stats['exp W'] += 1; continue
            hit = []
            for ci, Xp in enumerate(c['Xps']):
                cols = pari.matconcat([g2.kron(pari.matid(6), Wb), g2.kron(Xp, pari.matid(6))])
                d = pari.denominator(cols); H = pari.mathnf(cols*d)/d
                GQ = H.mattranspose()*g2.kron(c['A6'], GM)*H
                if pari.denominator(GQ) != 1 or any(int(GQ[i, i]) % 2 for i in range(36)): hit.append(None); continue
                hit.append(ords2(GQ))
            if all(x is None for x in hit): stats['not even'] += 1; continue
            if not any(x in c['pats'] for x in hit if x): stats['pattern'] += 1; continue
            stats['kept'] += 1
            res.append(dict(k=k, GM=str(GM), Wb=str(Wb), ords=[list(x[1]) if x else None for x in hit], l=[x[0] if x else None for x in hit]))
    return fi, dict(stats), res

FORMS = forms()

def main():
    workers = int(sys.argv[2]) if len(sys.argv) > 2 else 4
    os.makedirs(OUT, exist_ok=True)
    if sys.argv[1] == '--collect':
        print(f'{len(FORMS)} block-diagonal Jordan forms of rank 6, scales 1..16', flush=True)
        tot = collections.Counter(); cands = []; t0 = time.time()
        with Pool(workers) as pool:
            for j, (fi, st, res) in enumerate(pool.imap_unordered(job, range(len(FORMS)), chunksize=8)):
                tot.update(st); cands += res
                if j % 200 == 199: print(f'  {j+1}/{len(FORMS)}: {dict(tot)} ({time.time()-t0:.0f}s)', flush=True)
        print('total', dict(tot), flush=True)
        json.dump(cands, open(f'{OUT}/loc_cands.json', 'w'))
    elif sys.argv[1] == '--sig':
        import sigscreen as S
        cands = json.load(open(f'{OUT}/loc_cands.json'))
        f = f'{OUT}/loc_sigs.json'; done = json.load(open(f)) if os.path.exists(f) else {}
        P = set(v['h'] for v in json.load(open(f'{OUT}/sigs_P.json')).values()) | \
            set(v['h'] for v in json.load(open(f'{OUT}/sigs_P_unmatched.json')).values())
        todo = [(i, c['GM'], c['Wb']) for i, c in enumerate(cands) if str(i) not in done]
        t0 = time.time()
        with Pool(workers) as pool:
            for j, (i, r) in enumerate(pool.imap_unordered(S.Q_job, todo, chunksize=2)):
                done[str(i)] = {str(ci): (S.h(x['sig']) if x['sig'] is not None else 'BIG') for ci, x in r.items()}
                hits = [ci for ci, hh in done[str(i)].items() if hh in P or hh == 'BIG']
                if hits: print(f'  !! candidate {i} class {hits}: matches a P class (or BIG)', flush=True)
                if j % 100 == 99:
                    json.dump(done, open(f, 'w')); print(f'  {j+1}/{len(todo)} ({time.time()-t0:.0f}s)', flush=True)
        json.dump(done, open(f, 'w'))
        surv = [(i, ci) for i, v in done.items() for ci, hh in v.items() if hh in P or hh == 'BIG']
        Qh = set(hh for v in done.values() for hh in v.values())
        print(f'local Q types: {len(cands)}; distinct -Q classes {len(Qh)}; survivors (match a P class): {len(surv)} {surv[:20]}')

if __name__ == '__main__':
    main()
