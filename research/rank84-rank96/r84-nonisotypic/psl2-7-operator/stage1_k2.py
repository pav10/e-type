"""Stage 1 for k = 2 (class 4, |C(y)| = 23328): complete list of data up to C(y), t = 1..6 (t = 0 is complete by A7).

T_N: t = 1 all lines (open_k2.lines, complete); other t from open_k2.search over C(y)-orbit representatives of the seed
vector (complete up to C(y), caches cache_k2_t<t>).  Each T_N with q >= 8 on N is glued with every T_R; glued operators
with q >= 8 on K are reduced to C(y)-orbits by a canonical form (lexicographically least conjugate g^-1 T g over all of
C(y)), and one per orbit gets the character and the primal/dual Lambda_P tests.
Output data_complete/k2_c4_t<t>.json.   Usage: python3 stage1_k2.py [--workers=W] t [t ...]"""
import sys, os, json, time, collections
import numpy as np
import open_k2 as K
from open_k2 import pari, M, L, gram, Bm, R, N, n, y, G
import operator_search as o
import stage1
stage1.watchdog(7000)
WORKERS = int(next((a.split('=')[1] for a in sys.argv if a.startswith('--workers=')), '1'))
ts = [int(a) for a in sys.argv[1:] if a[0] != '-']
t0 = time.time()
# all of C(y)
gens = [np.array(g, dtype=np.int64) for g in K.CGEN]; I12 = np.eye(12, dtype=np.int64)
el = {I12.tobytes(): I12}; fr = [I12]
while fr:
    nf = []
    for A in fr:
        for g in gens:
            B = A@g
            if B.tobytes() not in el: el[B.tobytes()] = B; nf.append(B)
    fr = nf
GS = np.array(list(el.values())); GI = np.array([np.round(np.linalg.inv(g)).astype(np.int64) for g in GS])
print(f'|C(y)| = {len(GS)} ({time.time()-t0:.0f}s)', flush=True); assert len(GS) == 23328
def canon(T):
    C = np.einsum('gij,jk,gkl->gil', GI, T, GS).reshape(len(GS), -1)
    idx = np.arange(len(C))
    for c in range(C.shape[1]):
        col = C[idx, c]; idx = idx[col == col.min()]
        if len(idx) == 1: break
    U = np.unique(C, axis=0)
    return C[idx[0]].reshape(12, 12), len(U)
yR = pari.matsolve(R.mattranspose(), (R*y).mattranspose()).mattranspose()
TR, _, _, _ = o.enum_TR(R, yR)
C = pari.matconcat([N.mattranspose(), R.mattranspose()]).mattranspose(); Ci = C**-1
Cn = np.array(L(C), dtype=np.int64); Ci3 = np.array(L(3*Ci), dtype=np.int64)
key = lambda P: (P % 3).tobytes()
kr = collections.defaultdict(list)
for Bt in TR: kr[key(Ci3[:, n:]@Bt@Cn[n:])].append(Bt)
yr = np.array(L(stage1.M(o.YS[4]['y'])), dtype=np.int64)
def qN(A):
    Q = (7*np.eye(n, dtype=np.int64) - A)@G
    img = pari.qflllgram(M(Q.tolist()), 4)[1]
    if int(pari.matsize(img)[1]) == 0: return 99
    Gm = img.mattranspose()*M(Q.tolist())*img
    return int(pari("(G)->my(R=qflllgram(G),H=R~*G*R,b=vecmin(vector(#H,i,H[i,i])),v=qfminim(H,b-1,,2)[3]); if(#v==0,b,vecmin(apply(w->qfeval(H,w),Vec(v))))")(Gm))
for t in ts:
    if t == 1:
        TN = K.lines(); how = 'all lines'
    else:
        side, r, bound = K.CASES[t]
        V, nv = K.vectors(bound); V = V[[i for i in range(len(V)) if np.gcd.reduce(V[i]) == 1]]
        reps, sizes = K.orbit_reps(V)
        cache = f'{o.HERE}/cache_k2_t{t}'; os.makedirs(cache, exist_ok=True)
        todo = [(ii, i) for ii, i in enumerate(reps) if not os.path.exists(f'{cache}/rep{ii}.npy')]
        print(f't={t}: side N{side} rank {r}, seeds of norm <= {bound}: {len(reps)} orbits, {len(todo)} to search', flush=True)
        K.JOB = (V, side, r, t, cache)
        from multiprocessing import get_context
        with get_context('fork').Pool(WORKERS) as pool:
            for ii, cnt, dt in pool.imap_unordered(K.work, todo):
                print(f'   seed {ii+1}/{len(reps)}: {cnt} T_N ({dt:.0f}s; total {time.time()-t0:.0f}s)', flush=True)
        TN = {}
        for ii in range(len(reps)):
            for X in np.load(f'{cache}/rep{ii}.npy'): TN[X.tobytes()] = X + 3*np.eye(n, dtype=np.int64)
        TN = list(TN.values()); how = f'{len(reps)} seed orbits'
    good = [A for A in TN if qN(A) >= 8]
    seen = {}; nglued = 0
    for A in good:
        for Bt in kr.get(key(-(Ci3[:, :n]@A@Cn[:n])), []):
            D = np.zeros((12, 12), dtype=np.int64); D[:n, :n] = A; D[n:, n:] = Bt
            T3 = Ci3@D@Cn; assert (T3 % 3 == 0).all(); T = T3//3; nglued += 1
            q = stage1.qmin(M(T.tolist()))
            if q is None or q < 8: continue
            c, size = canon(T)
            if c.tobytes() not in seen: seen[c.tobytes()] = (c, size, q)
    print(f't={t}: {len(TN)} T_N ({how}), {len(good)} with q_N >= 8, {nglued} glued, {len(seen)} C(y)-orbits with q >= 8 '
          f'({time.time()-t0:.0f}s)', flush=True)
    recs = []; d = 12-4-t
    for c, size, q in seen.values():
        v7, mp, md = stage1.verdict(yr, c); a = (t + 10 - v7)//2
        rec = dict(T=c.tolist(), orbit=size, q=q, a=a, char=[t, a, t+2-a, d, 2], primal_le14=mp, dual_le14=md,
                   survives=(mp == 0 and md == 0))
        recs.append(rec); print('  ', {x: rec[x] for x in rec if x != 'T'}, flush=True)
    json.dump(dict(k=2, cls=4, t=t, d=d, y=yr.tolist(), orbits=recs, complete=True), open(stage1.OUT/f'k2_c4_t{t}.json', 'w'))
    chars = collections.Counter(tuple(r['char']) for r in recs); surv = collections.Counter(tuple(r['char']) for r in recs if r['survives'])
    print(f'summary t={t}: orbits per character {dict(chars)}; surviving {dict(surv)}', flush=True)
