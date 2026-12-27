"""Open triples for k = 2 (class 4 in classes.json): t = 1, 3, 5, 6.
N = K^y has rank 8 and det 3^6 (disc Z/9 + (Z/3)^4).  Write N1, N7 for the 7- and (-1)-eigenlattices of T_N in N; the glue
N/(N1+N7) is a 2-group Gamma of exponent <= 8, and N = N1 + N7 3-adically.  q >= 8 says pi_7(N) has minimum >= 1,
so det pi_7(N) = 3^a7 / |Gamma| >= gamma_d^-d.  This bounds the shortest vector w of the small one of N1, N7:
  t = 6 (N7 rank 2): |Gamma| <= 32, det N7 <= 864, |w|^2 <= 32
  t = 5 (N7 rank 3): |Gamma| <= 128, det N7 <= 10368, |w|^2 <= 26
  t = 3 (N1 rank 3): det N1 = 3^a1 |Gamma| <= 8 * 3^6 = 5832, |w|^2 <= 22
  t = 1 (N1 = Zv):   |v|^2 = 3^a1 |Gamma| <= 9 * 8 = 72   (direct enumeration of lines)
Up to C(y) (centraliser of y in Aut K, which also permutes the T_R) w is an orbit representative; with w as first basis
vector, X = T_N - 3 has first row -4w (w in N7) or +4w (w in N1).  The other rows are backtracked as in operator_search,
with q >= 8 pruning and with rank pruning: Q = (4 - X)G (side N7) or (4 + X)G (side N1) is 8 x the Gram matrix of the
projections and has rank d resp. t.
Usage: python3 open_k2.py [t ...]"""
import json, re, sys, time, collections, itertools
import numpy as np
import operator_search as o
from operator_search import pari, M, L, lll_basis, YS, gram, Bm, short, qmin
CI = 4
y = M(YS[CI]['y']); I12 = pari.matid(12)
N = lll_basis(pari.matkerint((y-I12).mattranspose()).mattranspose())
R = lll_basis(pari.matkerint((I12+y+y*y).mattranspose()).mattranspose())
n = int(pari.matsize(N)[0]); k = (12-n)//2
G = np.array(L(gram(N, Bm)), dtype=np.int64)
txt = open(f'{o.HERE}/centralizer_{CI}.json').read().replace('\\\n', '')
CGEN = json.loads(re.sub(r'\s+', '', txt))
def onN(g): return np.array(L(pari.matsolve(N.mattranspose(), (N*M(g)).mattranspose()).mattranspose()), dtype=np.int64)
GENS = [onN(g) for g in CGEN]
for g in GENS: assert (g@G@g.T == G).all()
def vectors(bound):
    V = np.array(short(gram(N, Bm), bound), dtype=np.int64).reshape(-1, n)
    return V, np.einsum('ij,jk,ik->i', V, G, V)
def canon(v):  # sign normalisation
    nz = v[np.nonzero(v)[0][0]]
    return tuple(v if nz > 0 else -v)
def orbit_reps(V):
    idx = {canon(v): i for i, v in enumerate(V)}
    parent = list(range(len(V)))
    def find(a):
        while parent[a] != a: parent[a] = parent[parent[a]]; a = parent[a]
        return a
    for g in GENS:
        W = V@g
        for i, w in enumerate(W):
            j = idx[canon(w)]; a, b = find(i), find(j)
            if a != b: parent[a] = b
    orb = collections.defaultdict(list)
    for i in range(len(V)): orb[find(i)].append(i)
    return [min(v) for v in orb.values()], [len(v) for v in orb.values()]
V4, n4 = vectors(4); V4 = V4[n4 == 4]; V4 = np.vstack([V4, -V4])
V64, n64 = vectors(64); S64 = V64[n64 == 64]; S64 = np.vstack([S64, -S64])
print(f'N: {len(V4)} vectors of norm 4, {len(S64)} of norm 64; |C(y)| generators {len(GENS)}', flush=True)
rng = np.random.default_rng(0)
def complete(w):
    for _ in range(200000):
        B = np.vstack([w, V4[rng.choice(len(V4), n-1, replace=False)]])
        if abs(round(np.linalg.det(B.astype(float)))) == 1: return B
    return None
def search(w, side, r, tgt):
    """all X (std coords) with X^2 = 16, X G = G X^T, X w = -4w (side 7) / +4w (side 1), q-pruned, rank(Q) = r, trace -> tgt"""
    sgn = -1 if side == 7 else 1
    U = complete(w)
    if U is None: raise RuntimeError(('no completion', w))
    Ui = np.array(L(M(U.tolist())**-1), dtype=np.int64)
    Gp = U@G@U.T
    C = S64@Ui; CGp = C@Gp
    # every row i >= 1 satisfies (r_i G')[0] = (r_0 G')[i] = 4 sgn G'[0,i]: bucket candidates by (c G')[0]
    BK = {}
    for val in np.unique(CGp[:, 0]):
        sel = CGp[:, 0] == val; BK[int(val)] = (C[sel], CGp[sel])
    sgn = -1 if side == 7 else 1
    r0 = np.zeros(n, dtype=np.int64); r0[0] = 4*sgn
    out = []
    def Qrow(cg, i):   # Q[i, j] for all j (vectorised over candidates); side 7: Q = (4-X)G', side 1: (4+X)G'
        return 4*Gp[i][None, :] - cg if side == 7 else 4*Gp[i][None, :] + cg
    def qrow(Qr, i):   # q matrix entries row i
        return Qr if side == 7 else 8*Gp[i][None, :] - Qr
    def rec(rows, Q, S):
        i = len(rows)
        if i == n:
            X = np.array(rows)
            if (X@Gp == Gp@X.T).all() and (X@X == 16*np.eye(n, dtype=np.int64)).all():
                t = (int(np.trace(X))//4 + n)//2
                if t == tgt: out.append(Ui@X@U)
            return
        if 4*sgn*int(Gp[0][i]) not in BK: return
        c, cg = BK[4*sgn*int(Gp[0][i])]
        mask = np.ones(len(c), dtype=bool)
        for j, rj in enumerate(rows):
            rjG = rj@Gp
            mask &= (cg@rj == 16*Gp[j][i]) & (cg[:, j] == rjG[i])
        c, cg = c[mask], cg[mask]
        if not len(c): return
        Qr = Qrow(cg, i); qr = qrow(Qr, i)
        qi = qr[:, i]; mask = (qi == 0) | (qi >= 8)
        qprev = [qrow(Qrow((rj@Gp)[None, :], j), j)[0] for j, rj in enumerate(rows)]
        for j in range(i):
            qj = qprev[j][j]; qij = qr[:, j]
            for s in (1, -1):
                v = qi + qj + 2*s*qij; mask &= (v == 0) | (v >= 8)
            mask &= qi*qj - qij*qij >= 0
        # rank pruning on Q
        Ss = list(S); QSS = np.array([[Q[a][b] for b in Ss] for a in Ss], dtype=object)
        D = int(pari.matdet(M(QSS.tolist()))); adj = np.array(L(pari.matadjoint(M(QSS.tolist()))), dtype=np.int64)
        QiS = Qr[:, Ss]
        for j in range(i):
            if j in S: continue
            beta = adj@np.array([Q[a][j] for a in Ss], dtype=np.int64)
            mask &= D*Qr[:, j] == QiS@beta
        sig = D*Qr[:, i] - np.einsum('ij,jk,ik->i', QiS, adj, QiS)
        mask &= sig >= 0
        if len(S) == r: mask &= sig == 0
        for idx in np.nonzero(mask)[0]:
            row = c[idx]; Qnew = [list(qq) for qq in Q]
            newrow = [int(x) for x in Qr[idx, :i+1]]
            for j in range(i): Qnew[j].append(newrow[j])
            Qnew.append(newrow)
            if PRUNEMIN and i >= 2:   # q >= 8 on the whole span of e_0..e_i (q = Q on side 7, 8G' - Q on side 1)
                qb = np.array(Qnew, dtype=np.int64) if side == 7 else 8*Gp[:i+1, :i+1] - np.array(Qnew, dtype=np.int64)
                if not qmin_ok(qb): continue
            rec(rows+[row], Qnew, S + ([i] if sig[idx] > 0 else []))
    Q0 = [[int(4*Gp[0][0] - (r0@Gp)[0]) if side == 7 else int(4*Gp[0][0] + (r0@Gp)[0])]]
    rec([r0], Q0, [0])
    return out
PRUNEMIN = '--prunemin' in sys.argv
def qmin_ok(qb):
    Qp = M(qb.tolist()); KT = pari.qflllgram(Qp, 4); img = KT[1]
    if int(pari.matsize(img)[1]) == 0: return True
    Gm = img.mattranspose()*Qp*img
    return int(pari("(G)->#qfminim(G,7,1,2)[3]")(Gm)) == 0
CASES = {6: (7, 2, 32), 5: (7, 3, 26), 3: (1, 3, 22),
         # stage 1 (complete lists).  t = 4: det pi_7(N) = 3^a7/|Gamma| >= gamma_4^-4 = 1/4, so det N1 = 3^(6-a7)|Gamma|
         # <= 4*3^6 and min N1^4 <= 4*2916 < 11^4.  t = 2: Gamma has exponent <= 8 in the 2-part of N1*/N1 (rank 2), so
         # |Gamma| <= 64, det N7 <= 64*3^6 and min N7^6 <= (64/3)*46656 < 10^6, i.e. min N7 <= 8 (10 used for margin).
         4: (1, 4, 10), 2: (7, 6, 10)}
def glue_and_q(TNlist):
    """T_N list (std N coords) -> per-t list of q-min of glued operators on K (as in operator_search.run)"""
    yR = pari.matsolve(R.mattranspose(), (R*y).mattranspose()).mattranspose()
    TR, _, _, _ = o.enum_TR(R, yR)
    GR = np.array(L(gram(R, Bm)), dtype=np.int64)
    C = pari.matconcat([N.mattranspose(), R.mattranspose()]).mattranspose(); Ci = C**-1
    Cn = np.array(L(C), dtype=np.int64); Ci3 = np.array(L(3*Ci), dtype=np.int64)
    key = lambda P: (P % 3).tobytes()
    kr = collections.defaultdict(list)
    for Bt in TR: kr[key(Ci3[:, n:]@Bt@Cn[n:])].append(Bt)
    res = []
    for A in TNlist:
        for Bt in kr.get(key(-(Ci3[:, :n]@A@Cn[:n])), []):
            D = np.zeros((12, 12), dtype=np.int64); D[:n, :n] = A; D[n:, n:] = Bt
            T = Ci*M(D.tolist())*C
            assert pari.denominator(T) == 1 and T*Bm == Bm*T.mattranspose() and y*T == T*y*y
            res.append(qmin(T))
    return len(TR), res
def lines():
    """t = 1: N1 = Zv with 8E integral, |v|^2 <= 72"""
    V, nv = vectors(72); out = []
    for v, vv in zip(V, nv):
        if np.gcd.reduce(v) != 1: continue
        g = np.gcd.reduce(v@G)
        if (8*g) % vv: continue
        E8 = (8//1)*np.outer(v@G, v)   # x -> 8 (x,v)/(v,v) v  :  matrix (G v^T v)*8/(v,v)
        E8 = np.outer(G@v, v)*8
        assert (E8 % vv == 0).all()
        A = E8//vv - np.eye(n, dtype=np.int64)
        out.append(A)
    return out
JOB = None
def work(item):
    ii, i = item; V, side, r, t, cache = JOB; t1 = time.time()
    out = search(V[i], side, r, t)
    arr = np.array(out, dtype=np.int64).reshape(-1, n, n)
    np.save(f'{cache}/rep{ii}.tmp.npy', arr); os.replace(f'{cache}/rep{ii}.tmp.npy', f'{cache}/rep{ii}.npy')
    return ii, len(out), time.time()-t1
import os
WORKERS = int(next((a.split('=')[1] for a in sys.argv if a.startswith('--workers=')), '1'))
if __name__ == '__main__':
    ts = [int(a) for a in sys.argv[1:] if a[0] != '-'] or [1, 6, 5, 3]
    summary = {}
    for t in ts:
        t0 = time.time()
        if t == 1:
            TN = lines()
            print(f't=1: {len(TN)} lines with 8E integral', flush=True)
        else:
            side, r, bound = CASES[t]
            V, nv = vectors(bound)
            keep = [i for i in range(len(V)) if np.gcd.reduce(V[i]) == 1]
            V = V[keep]
            reps, sizes = orbit_reps(V)
            print(f't={t}: side N{side}, rank {r}; {len(V)} primitive vectors of norm <= {bound}, {len(reps)} C(y)-orbits', flush=True)
            import os
            from multiprocessing import get_context
            cache = f'{o.HERE}/cache_k2_t{t}'; os.makedirs(cache, exist_ok=True)
            todo = [(ii, i) for ii, i in enumerate(reps) if not os.path.exists(f'{cache}/rep{ii}.npy')]
            print(f'   {len(reps)-len(todo)} representatives cached, {len(todo)} to do with {WORKERS} workers', flush=True)
            JOB = (V, side, r, t, cache)
            with get_context('fork').Pool(WORKERS) as pool:
                for ii, cnt, dt in pool.imap_unordered(work, todo):
                    print(f'   rep {ii+1}/{len(reps)}: {cnt} T_N ({dt:.0f}s; total {time.time()-t0:.0f}s)', flush=True)
            TN = {}
            for ii in range(len(reps)):
                for X in np.load(f'{cache}/rep{ii}.npy'):
                    TN[X.tobytes()] = X + 3*np.eye(n, dtype=np.int64)
            TN = list(TN.values())
        # q on N
        good = []
        for A in TN:
            Q = (7*np.eye(n, dtype=np.int64) - A)@G
            KT = pari.qflllgram(M(Q.tolist()), 4); img = KT[1]
            Gm = img.mattranspose()*M(Q.tolist())*img
            mq = int(pari("(G)->my(R=qflllgram(G),H=R~*G*R,b=vecmin(vector(#H,i,H[i,i])),v=qfminim(H,b-1,,2)[3]); if(#v==0,b,vecmin(apply(w->qfeval(H,w),Vec(v))))")(Gm))
            if mq >= 8: good.append(A)
        ntr, qs = glue_and_q(good)
        print(f't={t}: {len(TN)} T_N, {len(good)} with q_N >= 8; {ntr} T_R; {len(qs)} glued; q-min values {dict(sorted(collections.Counter(qs).items()))}  ({time.time()-t0:.0f}s)', flush=True)
        summary[t] = dict(TN=len(TN), TN_q8=len(good), glued=len(qs), glued_q8=sum(q >= 8 for q in qs))
    json.dump(summary, open(f'{o.HERE}/result_open_k2_' + '_'.join(map(str, ts)) + '.json', 'w'), indent=1)
