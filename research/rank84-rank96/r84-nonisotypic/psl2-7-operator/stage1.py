"""Stage 1 of ../psl2-7-build/PLAN_stage34.md for k = 3, 4 (complete lists of data up to C(y), with the operators).

For a class ci of y (fixed y, so every datum is covered up to isometry: all classes are real) and a value of t:
  1. all glued operators T with q >= 8 on N and on R (enum_TN, enum_TR, the mod-3 glue hash of operator_search.run);
  2. orbits under conjugation by C_Aut(K)(y) (T -> g^-1 T g, row convention), via union-find on the generators;
  3. per orbit representative: q-min on K (>= 8 needed), then the character (a from T(R)), then Lambda_P primal and
     dual minima (no vector of norm <= 14 on either side needed; ../psl2-7-build/lambda_p.py, invariants.py).
Output data_complete/k<k>_c<ci>_t<t>.json: every orbit with its representative T (row convention), orbit size, q-min,
a, and the primal/dual verdict.  Usage: python3 stage1.py k ci t [t ...]"""
import json, sys, time, itertools, collections, re
from pathlib import Path
import numpy as np
import operator_search as o
from operator_search import pari, M, L, Bm, enum_TN, enum_TR, lll_basis, gram, YS, qmin
sys.path.insert(0, str(Path(o.HERE).parent/'psl2-7-build'))
import invariants as inv
from lambda_p import gram_lambda
OUT = Path(o.HERE)/'data_complete'; OUT.mkdir(exist_ok=True)

def load_gap(path):
    s = open(path).read().replace('\\\n', '')
    return [np.array(g, dtype=np.int64) for g in json.loads(re.sub(r'\s+', '', s))]

def glued_all(ci, twant):
    cl = YS[ci]; y = M(cl['y']); I = pari.matid(12)
    N = pari.matkerint((y-I).mattranspose()).mattranspose()
    R = pari.matkerint((I+y+y*y).mattranspose()).mattranspose()
    nN = 0 if (N is None or len(N) == 0) else int(pari.matsize(N)[0]); k = (12-nN)//2
    N = lll_basis(N); R = lll_basis(R)
    yR = pari.matsolve(R.mattranspose(), (R*y).mattranspose()).mattranspose()
    GN = np.array(L(gram(N, Bm)), dtype=np.int64); GR = np.array(L(gram(R, Bm)), dtype=np.int64)
    def form_min(Q):   # minimum of the PSD integral form Q off its kernel (None if Q = 0)
        Qp = M(Q.tolist()); img = pari.qflllgram(Qp, 4)[1]
        if int(pari.matsize(img)[1]) == 0: return None
        Gm = img.mattranspose()*Qp*img
        return int(pari("(G)->my(R=qflllgram(G),H=R~*G*R,b=vecmin(vector(#H,i,H[i,i])),v=qfminim(H,b-1,,2)[3]); if(#v==0,b,vecmin(apply(w->qfeval(H,w),Vec(v))))")(Gm))
    # q >= 8 on K implies q >= 8 on N and on R (sublattices), so these filters keep every datum with q >= 8
    TN = []
    for t, A in enum_TN(N):
        if t not in twant: continue
        mq = form_min((7*np.eye(nN, dtype=np.int64)-A)@GN)
        if mq is None or mq >= 8: TN.append((t, A))
    TR0, nsub, nsurv, minR = enum_TR(R, yR)
    TR = [Bt for Bt in TR0 if form_min((7*np.eye(2*k, dtype=np.int64)-Bt)@GR) >= 8]
    C = pari.matconcat([N.mattranspose(), R.mattranspose()]).mattranspose(); Ci = C**-1
    assert int(pari.denominator(Ci)) == 3
    Cin = np.array(L(3*Ci), dtype=np.int64); Cn = np.array(L(C), dtype=np.int64)
    phi = {}
    for g in itertools.product(range(3), repeat=len(Cin)):
        v = (np.array(g)@Cin) % 3; phi[tuple(v[:nN])] = tuple(v[nN:])
    keyR = collections.defaultdict(list)
    for Bt in TR: keyR[tuple(tuple(((g[nN:]@Bt) % 3).tolist()) for g in Cin)].append(Bt)
    out = collections.defaultdict(list)
    for t, A in TN:
        key = []
        for g in Cin:
            rN = tuple(((g[:nN]@A) % 3).tolist())
            if rN not in phi: key = None; break
            key.append(phi[rN])
        if key is None: continue
        for Bt in keyR.get(tuple(key), []):
            D = np.zeros((12, 12), dtype=np.int64); D[:nN, :nN] = A; D[nN:, nN:] = Bt
            T3 = Cin@D@Cn; assert (T3 % 3 == 0).all(); out[t].append(T3//3)
    return k, out, np.array(L(y), dtype=np.int64)

def orbits(Ts, gens):
    idx = {T.tobytes(): i for i, T in enumerate(Ts)}
    par = list(range(len(Ts)))
    def find(i):
        while par[i] != i: par[i] = par[par[i]]; i = par[i]
        return i
    ginv = [np.round(np.linalg.inv(g)).astype(np.int64) for g in gens]
    for i, T in enumerate(Ts):
        for g, gi in zip(gens, ginv):
            j = idx.get((gi@T@g).tobytes())
            assert j is not None, 'conjugate not in the list: enumeration incomplete or wrong action'
            a, b = find(i), find(j)
            if a != b: par[a] = b
    cl = collections.defaultdict(list)
    for i in range(len(Ts)): cl[find(i)].append(i)
    return [(v[0], len(v)) for v in cl.values()]

def verdict(yr, Tr):
    Yc, Tc = yr.T.copy(), Tr.T.copy()
    B = inv.lattice(gram_lambda(Yc, Tc)); Bl = inv.lll(B); Dl = inv.dual3(B)
    v7 = inv.v(pari.matdet(B), 7)[0]
    return v7, inv.minimum_le14(Bl), inv.minimum_le14(Dl)

def watchdog(limit_mb=6000):
    import threading, os
    def run():
        while True:
            rss = int(open('/proc/self/status').read().split('VmRSS:')[1].split()[0])//1024
            if rss > limit_mb: print(f'RSS {rss} MB above {limit_mb}: abort', flush=True); os._exit(3)
            time.sleep(1)
    threading.Thread(target=run, daemon=True).start()

if __name__ == '__main__':
    watchdog()
    kk, ci, ts = int(sys.argv[1]), int(sys.argv[2]), [int(a) for a in sys.argv[3:]]
    t0 = time.time()
    k, glued, yr = glued_all(ci, set(ts)); assert k == kk
    gens = load_gap(Path(o.HERE)/f'centralizer_{ci}.json')
    Bm_np = np.array(L(Bm), dtype=np.int64)
    assert all((g@yr == yr@g).all() and (g@Bm_np@g.T == Bm_np).all() for g in gens)
    for t in ts:
        Ts = glued.get(t, []); d = 12-2*k-t
        orb = orbits(Ts, gens) if Ts else []
        print(f'k={k} class {ci} t={t} d={d}: {len(Ts)} glued operators, {len(orb)} C(y)-orbits ({time.time()-t0:.0f}s)', flush=True)
        recs = []
        for rep, size in orb:
            Tr = Ts[rep]; q = qmin(M(Tr.tolist()))
            rec = dict(T=Tr.tolist(), orbit=size, q=q)
            if q is not None and q >= 8:
                v7, mp, md = verdict(yr, Tr)
                a = (t + 5*k - v7)//2; assert (t + 5*k - v7) % 2 == 0
                rec.update(a=a, char=[t, a, t+k-a, d, k], primal_le14=mp, dual_le14=md, survives=(mp == 0 and md == 0))
            recs.append(rec)
            print('  ', {x: rec[x] for x in rec if x != 'T'}, flush=True)
        json.dump(dict(k=k, cls=ci, t=t, d=d, y=yr.tolist(), glued=len(Ts), orbits=recs, complete=True),
                  open(OUT/f'k{k}_c{ci}_t{t}.json', 'w'))
        surv = collections.Counter(tuple(r['char']) for r in recs if r.get('survives'))
        chars = collections.Counter(tuple(r['char']) for r in recs if 'char' in r)
        print(f'  summary t={t}: q>=8 orbits per character {dict(chars)}; surviving {dict(surv)}', flush=True)
