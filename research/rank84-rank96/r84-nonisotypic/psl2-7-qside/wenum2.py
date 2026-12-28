"""Fast version of wenum.py (same dual-shortest flag; see its docstring for the proof of completeness).

Speed-ups: (1) the class loop over L^#/L is vectorised in numpy (z = U^-1 c, x = adj z / d reduced by rounding,
Gram column G x = z - G r is integral); x ~ -x identified by index; (2) the a-range per class is computed in closed form;
(3) exact necessary pre-filter |b - w|^2 >= m and |2b - w|^2 >= m over short vectors w of L_{k-1} before the exact
qfminim; (4) dedupe invariant = (det, SNF, qfrep counts up to m+4), then qfisom; (5) multiprocessing over the level;
(6) each level is checkpointed to data_wenum/ckpt_D{D}_m{m}_n{n}_k{k}.json and resumed.

Usage: python3 wenum2.py D [m=8] [n=6] [workers=4]"""
import sys, os, json, time, math
from fractions import Fraction
import numpy as np
from multiprocessing import Pool
import cypari2
pari = cypari2.Pari()
GK = {1: 1.0, 2: 4/3, 3: 2.0, 4: 4.0, 5: 8.0, 6: 64/3, 7: 64.0, 8: 256.0}
gam = lambda k: GK[k]**(1.0/k)
HERE = os.path.dirname(os.path.abspath(__file__))

def tomat(A):
    A = np.asarray(A); r, c = A.shape
    return pari.matrix(r, c, [int(x) for x in A.flatten()])
def tonp(M):
    r, c = int(pari.matsize(M)[0]), int(pari.matsize(M)[1])
    return np.array([[int(M[i, j]) for j in range(c)] for i in range(r)], dtype=np.int64)

def extend_np(args):
    """G (k1 x k1 int list), returns list of (k1+1)x(k1+1) Gram matrices (lists) with min >= m in the det window"""
    G, lo, hi, k, m, final_D = args
    Gp = tomat(G); Gn_ = np.array(G, dtype=np.int64); k1 = len(G)
    d = int(pari.matdet(Gp)); adj = tonp(pari.matadjoint(Gp))
    S = pari.matsnf(Gp, 1); U = S[0]; Dm = S[2]
    ds = [int(Dm[i, i]) for i in range(k1)]
    Uim = U**-1
    # columns of U^-1 matter only modulo G Z^k (x = G^-1 z mod Z^k): reduce them to keep int64 safe
    Uim = Uim - Gp*pari.round(Gp**-1*Uim)
    Ui = tonp(Uim)
    # all c in prod [0, d_i)
    grids = np.meshgrid(*[np.arange(x, dtype=np.int64) for x in ds], indexing='ij')
    C = np.stack([g.reshape(-1) for g in grids], axis=1)
    # identify c ~ -c: index of -c
    negC = (-C) % np.array(ds, dtype=np.int64)
    mult = np.cumprod([1] + ds[:0:-1])[::-1]                    # mixed radix (row-major)
    idx = C@mult; nidx = negC@mult
    C = C[idx <= nidx]
    Z = C@Ui.T
    num = Z@adj.T                                               # = d * x
    r = np.floor_divide(2*num + d, 2*d)                          # round(num/d)
    xn = num - d*r                                               # d * x (reduced)
    col = Z - r@Gn_.T                                            # G x, integral
    qd2 = np.einsum('ij,jk,ik->i', xn, Gn_, xn)                  # d^2 |x|^2
    lowk = (d/gam(k))**(k/(k - 1.0))
    cands = []                                                   # (row index, a)
    if final_D is not None:
        num_a = qd2 + final_D*d                                  # a = num_a / d^2
        ok = (num_a % (d*d) == 0)
        for i in np.nonzero(ok)[0]: cands.append((i, int(num_a[i]//(d*d))))
    else:
        tlo = max(lo, lowk)/d; thi = hi/d
        q = qd2/float(d*d)
        amin = np.ceil(q + tlo - 1e-9).astype(np.int64); amax = np.floor(q + thi + 1e-9).astype(np.int64)
        amin = np.maximum(amin, m)                               # |b|^2 = a >= m
        for i in np.nonzero(amax >= amin)[0]:
            for a in range(int(amin[i]), int(amax[i]) + 1):
                # exact t > 0 and window check in integers: t*d = a*d - qd2/d
                td = a*d*d - int(qd2[i])                         # = d^2 t
                if td <= 0: continue
                dk = td/d                                        # = d * t = d_k
                if dk < max(lo, lowk)*(1 - 1e-12) or dk > hi*(1 + 1e-12): continue
                cands.append((i, a))
    if QSIDE and DIVK.get(k, 1) > 1:
        # det L_k ∈ (D/N^{n-k}) Z when exp D(W) | N  (det L = det W · det(L^⊥ ∩ W^#), W^# products in (1/N)Z)
        cands = [(i, a) for i, a in cands if (a*d*d - int(qd2[i])) % d == 0 and ((a*d*d - int(qd2[i]))//d) % DIVK[k] == 0]
    if not cands: return []
    # pre-filter with short vectors of L_{k-1}
    sv = pari.qfminim(Gp, 4*m)
    W = tonp(sv[2]) if int(sv[0]) else np.zeros((k1, 0), dtype=np.int64)
    nw = np.einsum('ij,jk,ki->i', W.T, Gn_, W)
    out = []
    for i, a in cands:
        c = col[i]; cw = c@W
        if W.shape[1]:
            v1 = a - 2*np.abs(cw) + nw                           # |b ∓ w|^2
            if (v1 < m).any(): continue
            v2 = 4*a - 4*np.abs(cw) + nw                         # |2b ∓ w|^2
            if (v2 < m).any(): continue
        Gn = np.zeros((k1 + 1, k1 + 1), dtype=np.int64)
        Gn[:k1, :k1] = Gn_; Gn[:k1, k1] = c; Gn[k1, :k1] = c; Gn[k1, k1] = a
        P = tomat(Gn)
        if int(pari.qfminim(P, m - 1, 0)[0]) > 0: continue
        # canonicity: L_{k-1} = L_k ∩ u^⊥ must come from a SHORTEST dual vector u: |u|^2 = d/d_k, i.e. no dual vector
        # v with v^T adj_k v < d  (adj_k = d_k G_k^{-1}).  Every L_k has such a parent, so this loses nothing.
        if int(pari.qfminim(pari.matadjoint(P), d - 1, 0)[0]) > 0: continue
        if final_D is not None and QSIDE and not qside_ok(P, m): continue
        U = pari.qflllgram(P); R = U.mattranspose()*P*U
        inv = (int(pari.matdet(R)), str(pari.matsnf(R)), str(pari.qfrep(R, m + 4)))
        out.append((inv, tonp(R).tolist()))
    return out

QSIDE = '--qside' in sys.argv
NEXP = 96            # exponent bound of D(W): 2^5 * 3 (PLAN_stage3 §5b)
DIVK = {}            # k -> required divisor of det L_k, set in run()
def qside_ok(P, m, maxexp2=5):
    """PLAN_stage3 §5b filters: D_3 = (Z/3)^3, 2-exponent <= maxexp2, min sqrt3·W^(3) >= m"""
    snf = [int(x) for x in pari.matsnf(P)]
    def val(x, p):
        c = 0
        while x % p == 0: x //= p; c += 1
        return c
    if sorted(val(x, 3) for x in snf if x % 3 == 0) != [1, 1, 1]: return False
    if max(val(x, 2) for x in snf) > maxexp2: return False
    n = int(pari.matsize(P)[0]); Gi = P**-1; d = int(pari.denominator(Gi)); d2 = 2**val(d, 2)
    B = pari.matconcat([pari.matid(n), d2*Gi]); den = pari.denominator(B); H = pari.mathnf(B*den)/den
    G3 = 3*H.mattranspose()*P*H
    if pari.denominator(G3) != 1: return False
    return int(pari.qfminim(G3, m - 1, 0)[0]) == 0

def stream_last2(args):
    """rank n-2 parent -> rank n-1 children (deduped locally) -> rank n lattices"""
    G, lo1, hi1, lo2, hi2, n, m, D = args
    loc = Store(m); res = []
    for item in extend_np((G, lo1, hi1, n - 1, m, None)): loc.add(item)
    for H in loc.items: res += extend_np((H, lo2, hi2, n, m, D))
    return res

class Store:
    def __init__(self, m): self.m = m; self.buckets = {}; self.items = []
    def add(self, item):
        inv, Gl = item; b = self.buckets.setdefault(inv, [])
        if b:
            G = tomat(Gl)
            for H in b:
                if pari.qfisom(tomat(H), G) != 0: return False
        b.append(Gl); self.items.append(Gl); return True

def run(D, m=8, n=6, workers=4, log=print, stream=False):
    hi = {n: float(D)}
    for k in range(n, 1, -1): hi[k - 1] = gam(k)*hi[k]**((k - 1.0)/k)
    lo = {k: m**k/GK[k] for k in range(1, n + 1)}
    log(f'D = {D}, m = {m}: windows ' + ', '.join(f'{k}:[{lo[k]:.0f},{hi[k]:.1f}]' for k in range(1, n + 1)))
    if QSIDE:
        for k in range(1, n):
            q = Fraction(D, NEXP**(n - k))
            DIVK[k] = q.numerator if q.denominator == 1 else 1
        log(f'  det divisibility (qside): {DIVK}')
    ck = lambda k: f'{HERE}/data_wenum/ckpt_D{D}_m{m}_n{n}_k{k}.json'
    level = [[[x]] for x in range(m, int(math.floor(hi[1] + 1e-9)) + 1)]; k0 = 2
    for k in range(n, 1, -1):
        if os.path.exists(ck(k)):
            level = json.load(open(ck(k))); k0 = k + 1
            if QSIDE and DIVK.get(k, 1) > 1:
                level = [G for G in level if int(pari.matdet(tomat(G))) % DIVK[k] == 0]
            log(f'  resumed rank {k}: {len(level)}'); break
    with Pool(workers) as pool:
        if stream and k0 <= n - 1:
            for k in range(k0, n - 1):
                st = Store(m); t0 = time.time()
                for res in pool.imap_unordered(extend_np, [(G, lo[k], hi[k], k, m, None) for G in level], chunksize=4):
                    for it in res: st.add(it)
                level = st.items; json.dump(level, open(ck(k), 'w'))
                log(f'  rank {k}: {len(level)} classes ({time.time()-t0:.0f}s)')
            st = Store(m); t0 = time.time(); nc = 0; start = 0
            pf = ck(n) + '.partial'
            if os.path.exists(pf):
                pd = json.load(open(pf))
                if pd.get('ordered'):
                    start = pd['done']
                    for Gl in pd['items']:
                        R = tomat(Gl); st.add(((int(pari.matdet(R)), str(pari.matsnf(R)), str(pari.qfrep(R, m + 4))), Gl))
                    log(f'  resumed stream at {start} with {len(st.items)} classes')
            jobs = [(G, lo[n-1], hi[n-1], lo[n], hi[n], n, m, D) for G in level[start:]]
            for i0, res in enumerate(pool.imap(stream_last2, jobs, chunksize=1)):
                i = i0 + start
                for it in res: nc += 1; st.add(it)
                if (i + 1) % 500 == 0:
                    log(f'    stream: {i+1}/{len(level)} rank-{n-2} parents, {nc} cand, {len(st.items)} rank-{n} classes ({time.time()-t0:.0f}s)')
                    json.dump(dict(done=i + 1, ordered=True, items=st.items), open(pf + '.tmp', 'w')); os.replace(pf + '.tmp', pf)
            log(f'  rank {n}: {len(st.items)} classes ({time.time()-t0:.0f}s)')
            return st.items
        for k in range(k0, n + 1):
            st = Store(m); t0 = time.time(); ncand = 0
            jobs = [(G, lo[k], hi[k], k, m, D if k == n else None) for G in level]
            for i, res in enumerate(pool.imap_unordered(extend_np, jobs, chunksize=4)):
                for Gn in res: ncand += 1; st.add(Gn)
                if (i + 1) % 5000 == 0: log(f'    rank {k}: {i+1}/{len(level)} parents, {ncand} cand, {len(st.items)} classes ({time.time()-t0:.0f}s)')
            level = st.items
            json.dump(level, open(ck(k), 'w'))
            log(f'  rank {k}: {len(level)} classes from {ncand} candidates ({time.time()-t0:.0f}s)')
    return level

if __name__ == '__main__':
    D = int(sys.argv[1]); m = int(sys.argv[2]) if len(sys.argv) > 2 else 8
    n = int(sys.argv[3]) if len(sys.argv) > 3 else 6; w = int(sys.argv[4]) if len(sys.argv) > 4 and sys.argv[4].isdigit() else 4
    os.makedirs(f'{HERE}/data_wenum', exist_ok=True)
    res = run(D, m, n, w, log=lambda s: print(s, flush=True), stream='--stream' in sys.argv)
    json.dump(res, open(f'{HERE}/data_wenum/W_D{D}_m{m}_n{n}.json', 'w'))
