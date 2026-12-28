"""2-adic signature screen for all (L_P, L_Q, S4-class) pairs  (PLAN_stage3 §5g).

Invariant.  Every 2-glue is the graph of an S-equivariant anti-isometry X: D(L_P)_2 -> D(L_Q)_2 (both full, since
|D_P|_2 = |D_Q|_2 and L is 2-unimodular).  X maps y-fixed elements to y-fixed elements, and for v y-fixed
    q(Xv) = -q(v),   b(Xv, s Xv) = -b(v, s v)   for every s in S.
So the multiset of signatures  sig(v) = (16 q(v) mod 32, 16 b(v, s v) mod 16 for s in DREPS),  v in D^y,
must agree for D_P and for -D_Q.  (Validated against direct lattice computation in antiiso/g1b checks.)

Output: data_assembly/sigs_P.json, sigs_Q.json (checkpointed), sigscreen.json (survivors).
Usage: python3 sigscreen.py [workers]"""
import sys, os, json, gzip, time, hashlib, collections
import numpy as np
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__))
OP = f'{HERE}/../psl2-7-operator'
sys.path.insert(0, OP); sys.path.insert(0, HERE)
OUT = f'{HERE}/data_assembly'

_ctx = {}
BIG = 1 << int(os.environ.get('SIG_LOG2MAX', 24))
def ctx():
    if _ctx: return _ctx
    import stage3 as s3
    from stage3 import pari, lp, ALL
    import glue2 as g2
    pari.allocatemem(2*10**9)
    gens = (lp.Pg, lp.Yg, lp.Wg)
    words = {lp.E_: ()}; fr = [lp.E_]
    while fr:
        nf = []
        for x in fr:
            for a, g in enumerate(gens):
                y = lp.mul(g, x)
                if y not in words: words[y] = (a,) + words[x]; nf.append(y)
        fr = nf
    elts = [lp.Yg] + [ALL[i] for i in s3.DREPS]          # y first, then double-coset reps
    cls = g2.s4_classes()
    _ctx.update(s3=s3, pari=pari, lp=lp, ALL=ALL, g2=g2, gens=gens, words=words, elts=elts, cls=cls)
    return _ctx

def signature(G, acts, tors=None):
    """tors=m: only the m-torsion subgroup.  canonical multiset of signatures of D(G)_2^y; acts = [y, s_1, ...] integer matrices (pari)"""
    import antiiso as AI
    c = ctx(); g2 = c['g2']
    D = g2.Disc(G, acts); Sy = AI.ydata(D)
    ns = len(Sy.A); d0 = np.array(Sy.d, dtype=np.int64)
    step = np.array([x//np.gcd(x, tors) for x in d0], dtype=np.int64) if tors else np.ones(len(d0), dtype=np.int64)
    d = d0 // step; tot = int(np.prod(d)); CH = 1 << 20
    if tot > BIG: return None, Sy.d
    Mq = Sy.B16.astype(np.float64); Ms = [(Sy.B16@Sy.A[t]).astype(np.float64) for t in range(ns)]
    cnt = collections.Counter()
    for start in range(0, tot, CH):
        idx = np.arange(start, min(tot, start + CH), dtype=np.int64); E = np.empty((len(idx), len(d)), dtype=np.int64)
        for j in range(len(d) - 1, -1, -1): E[:, j] = (idx % d[j])*step[j]; idx //= d[j]
        Ef = E.astype(np.float64)                 # exact: entries < 8, products < 2^53
        cols = [np.rint(((Ef@Mq)*Ef).sum(1)).astype(np.int64) % 32]
        for t in range(ns):                       # 16 b(v, A_t v) = v^T B16 A_t v mod 16 (no reduction needed)
            cols.append(np.rint(((Ef@Ms[t])*Ef).sum(1)).astype(np.int64) % 16)
        # pack: q (5 bits) + 20 x 4 bits = 85 bits -> two uint64 keys, then np.unique (exact, no Python tuples)
        k1 = cols[0].astype(np.uint64); k2 = np.zeros(len(k1), dtype=np.uint64)
        for t in range(1, len(cols)):
            if t <= 14: k1 = (k1 << np.uint64(4)) | cols[t].astype(np.uint64)
            else: k2 = (k2 << np.uint64(4)) | cols[t].astype(np.uint64)
        keys = np.stack([k1, k2], 1).view(np.dtype([('a', np.uint64), ('b', np.uint64)])).ravel()
        u, c = np.unique(keys, return_counts=True)
        for (a, b), n in zip(u.tolist(), c.tolist()):
            row = []
            for t in range(14, 0, -1): row.append(int(a >> (4*(14 - t))) & 15)
            row = [int(a >> 56)] + row[::-1]
            nb = len(cols) - 15
            row += [int(b >> (4*(nb - 1 - i))) & 15 for i in range(nb)]
            cnt[tuple(row)] += n
    return sorted([list(k), v] for k, v in cnt.items()), Sy.d

def neg(sig):
    return sorted([[(-k[0]) % 32] + [(-x) % 16 for x in k[1:]], v] for k, v in sig)

def P_job(key):
    c = ctx(); s3, pari, ALL = c['s3'], c['pari'], c['ALL']
    datum, idx = map(int, key.split(','))
    cl = [x for x in json.load(open(f'{OP}/data_k0/k0_classes.json')) if x['survives']]
    T = np.array(cl[datum]['T'], dtype=np.int64)
    st = s3.Setup(np.eye(12, dtype=np.int64), T.T.copy())
    cand = json.load(open(f'{OP}/data_stage3/k0_{datum}.json'))['candidates'][idx]
    Xb = pari(cand['basis']); Xi = Xb**-1; GL = Xb.mattranspose()*st.B*Xb
    acts = [Xi*st.act[ALL.index(g)]*Xb for g in c['elts']]
    sig, d = signature(GL, acts)
    return key, dict(sig=sig, d=d)

def Q_job(arg):
    qid, GMs, Wbs = arg
    c = ctx(); pari, g2, words, gens = c['pari'], c['g2'], c['words'], c['gens']
    GM = pari(GMs); Wb = pari(Wbs); res = {}
    for ci, cls in enumerate(c['cls']):
        perm = g2.point_action(cls); g6 = [g2.rho6(perm(g)) for g in gens]
        Xp = g2.xprime(g6)
        cols = pari.matconcat([g2.kron(pari.matid(6), Wb), g2.kron(Xp, pari.matid(6))])
        den = pari.denominator(cols); Hq = pari.mathnf(cols*den)/den
        GQ = Hq.mattranspose()*g2.kron(g2.A7m(g2.A6G), GM)*Hq; Hqi = Hq**-1
        def word6(w):
            M = np.eye(6, dtype=np.int64)
            for a in reversed(w): M = g6[a]@M
            return M
        acts = [Hqi*g2.kron(g2.A7m(word6(words[g])), pari.matid(6))*Hq for g in c['elts']]
        sig, d = signature(GQ, acts)
        res[ci] = dict(sig=neg(sig) if sig is not None else None, d=d)                  # stored already negated: compare with P directly
    return qid, res

def h(sig): return hashlib.sha1(json.dumps(sig).encode()).hexdigest()

def main():
    workers = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    os.makedirs(OUT, exist_ok=True)
    M = json.load(gzip.open(f'{HERE}/data_wenum/qpairs.json.gz'))['matches']
    qids = {}
    for k, v in M.items():
        for x in v: qids.setdefault((x['GM'], x['Wb']), len(qids))
    fP, fQ = f'{OUT}/sigs_P.json', f'{OUT}/sigs_Q.json'
    SP = json.load(open(fP)) if os.path.exists(fP) else {}
    SQ = json.load(open(fQ)) if os.path.exists(fQ) else {}
    t0 = time.time()
    with Pool(workers) as pool:
        todo = [k for k in M if k not in SP]
        for key, r in pool.imap_unordered(P_job, todo):
            assert r['sig'] is not None
            SP[key] = dict(d=r['d'], h=h(r['sig']), n=len(r['sig'])); print(f'P {key}: {len(r["sig"])} signatures', flush=True)
        json.dump(SP, open(fP, 'w'))
        todo = [(i, a, b) for (a, b), i in qids.items() if str(i) not in SQ or (BIG > (1 << 24) and SQ[str(i)]['0']['h'] == 'BIG')]
        for j, (qid, r) in enumerate(pool.imap_unordered(Q_job, todo, chunksize=4)):
            SQ[str(qid)] = {str(ci): (dict(d=x['d'], h=h(x['sig']), n=len(x['sig'])) if x['sig'] is not None else dict(d=x['d'], h='BIG', n=-1)) for ci, x in r.items()}
            if j % 100 == 99:
                json.dump(SQ, open(fQ, 'w')); print(f'Q {j+1}/{len(todo)} ({time.time()-t0:.0f}s)', flush=True)
        json.dump(SQ, open(fQ, 'w'))
    surv = collections.defaultdict(list); tot = 0
    for k, v in M.items():
        for mi, x in enumerate(v):
            q = SQ[str(qids[(x['GM'], x['Wb'])])]
            for ci in ('0', '1'):
                tot += 1
                if q[ci]['h'] == SP[k]['h'] or q[ci]['h'] == 'BIG': surv[k].append([mi, int(ci)] + (['BIG'] if q[ci]['h'] == 'BIG' else []))
    ns = sum(len(v) for v in surv.values())
    print(f'pairs x classes: {tot}; survive signature screen: {ns} on {len(surv)} L_P', flush=True)
    json.dump(dict(total=tot, survivors=surv), open(f'{OUT}/sigscreen.json', 'w'))

if __name__ == '__main__':
    main()
