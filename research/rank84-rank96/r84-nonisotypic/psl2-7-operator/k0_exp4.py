"""k = 0, glue exponent 4 (sigma = 2E - 1 with 2 sigma integral, sigma not in Aut K): complete list up to Aut(K).

sigma K = K' is an even r-neighbour of K isometric to K (r = dim of W = (2K' + 2K)/2K, a totally singular subspace of
K/2K).  For each Aut(K)-orbit representative W (k0_ts_orbits.g -> data_k0/ts_reps_<r>.json; 2, 9, 19, 33, 22, 13
orbits) and each of its 2^(r(r-1)/2) even lifts, K' is built; if K' ≅ K, all involutions of Aut(K ∩ K') swapping K
and K' are found (k0_neighbour.involutions_swapping) and turned into data T = 4 sigma + 3.
Output data_k0/exp4_r<r>.json (records: W index, lift, t, q, verdict).   Usage: python3 k0_exp4.py r [r ...]"""
import sys, json, itertools, time, collections, re
import numpy as np
import k0_neighbour as kn
from k0_neighbour import pari, B, M_, L_, hnf_rows
import stage1
from operator_search import qmin, M
I = np.eye(12, dtype=np.int64)
GK = M_(B.tolist())
def load(r):
    s = open(f'{kn.__file__.rsplit("/",1)[0]}/data_k0/ts_reps_{r}.json').read()
    return json.loads(re.sub(r'\s+', '', s))
def solve_f2(P, Rhs):
    """rows u_k with P u_k = Rhs[:, k] mod 2 (P of full row rank)"""
    r, n = P.shape; A = np.hstack([P % 2, Rhs % 2]).astype(np.int64); piv = []; row = 0
    for c in range(n):
        p = next((i for i in range(row, r) if A[i, c]), None)
        if p is None: continue
        A[[row, p]] = A[[p, row]]
        for i in range(r):
            if i != row and A[i, c]: A[i] ^= A[row]
        piv.append(c); row += 1
    assert row == r
    U = np.zeros((Rhs.shape[1], n), dtype=np.int64)
    for i, c in enumerate(piv): U[:, c] = A[i, n:]
    assert ((P@U.T) % 2 == Rhs % 2).all()
    return U
def lifts(Wbar):
    r = len(Wbar); W = np.array(Wbar, dtype=np.int64)
    # u_k with (u_k, w_j) = delta_kj mod 2
    P = (W@B) % 2                                                   # r x 12
    U = solve_f2(P, np.eye(r, dtype=np.int64))                     # rows u_k with P u_k = e_k
    assert ((U@B@W.T) % 2 == I[:r, :r]).all()
    a0 = np.zeros((r, r), dtype=np.int64)
    for i in range(r): a0[i, i] = ((W[i]@B@W[i])//4) % 2
    pairs = [(i, j) for i in range(r) for j in range(i+1, r)]
    for bits in itertools.product((0, 1), repeat=len(pairs)):
        a = a0.copy()
        for (i, j), b in zip(pairs, bits):
            a[i, j] = b; a[j, i] = (b + (W[i]@B@W[j])//2) % 2
        Wp = W + 2*(a@U)
        assert all((Wp[i]@B@Wp[i]) % 8 == 0 for i in range(r)) and all((Wp[i]@B@Wp[j]) % 4 == 0 for i, j in pairs)
        yield bits, Wp
def kprime2(W, Wp):
    """rows generating 2K' : 2M + span(Wp), M = {y in K : (y, w_i) even}"""
    P = (W@B) % 2
    k = pari('(P)->my(k=matker(Mod(P,2))); mathnf(concat(lift(k), 2*matid(12)))')(M_(P.tolist()))
    Mrows = np.array(L_(k), dtype=np.int64).T
    return np.vstack([2*Mrows, Wp])
if __name__ == '__main__':
    stage1.watchdog(7000)
    out_t = collections.Counter()
    for r in [int(a) for a in sys.argv[1:]]:
        reps = load(r); recs = []; t0 = time.time(); nK = 0; nlift = 0
        for wi, Wbar in enumerate(reps):
            W = np.array(Wbar, dtype=np.int64)
            for bits, Wp in lifts(Wbar):
                nlift += 1
                Kp2 = hnf_rows(kprime2(W, Wp)); G2 = Kp2@B@Kp2.T; assert (G2 % 4 == 0).all()
                Gp = M_((G2//4).tolist())
                if int(pari('(G)->qfminim(G,2,,0)[1]')(Gp)) > 0: continue
                if pari.qfisom(GK, Gp) == 0: continue
                nK += 1
                sig, info = kn.involutions_swapping(Kp2)
                if sig is None: print(f'  W{wi} lift {bits}: |Aut(M)| = {info["order"]} too large, SKIPPED', flush=True); recs.append(dict(W=wi, lift=bits, skipped=info)); continue
                for s2 in sig:
                    T = kn.datum_from_sigma(s2)
                    assert (T@B == B@T.T).all() and ((T-7*I)@(T+I) == 0).all()
                    t = int(round((np.trace(T)+12)/8)); q = qmin(M(T.tolist()))
                    rec = dict(W=wi, lift=list(bits), t=t, q=q, T=T.tolist())
                    if t in (2, 3, 4, 6) and q is not None and q >= 8:
                        v7, mp, md = stage1.verdict(I, T); rec.update(primal_le14=mp, dual_le14=md, survives=(mp == 0 and md == 0))
                    recs.append(rec)
                surv = sum(1 for x in recs if x.get('survives'))
                print(f'  r={r} W{wi} lift {bits}: K\' ≅ K; {info}; records {len(recs)}, survivors {surv} ({time.time()-t0:.0f}s)', flush=True)
        json.dump(dict(r=r, n_W=len(reps), n_lifts=nlift, n_Kprime_isometric=nK, records=recs),
                  open(f'{kn.__file__.rsplit("/",1)[0]}/data_k0/exp4_r{r}.json', 'w'))
        c = collections.Counter((x['t'], x.get('survives')) for x in recs if 't' in x and x.get('q') is not None and x['q'] >= 8)
        print(f'summary r={r}: {len(reps)} W, {nlift} lifts, {nK} with K\' ≅ K; q>=8 records by (t, survives): {dict(sorted(c.items(), key=str))}', flush=True)
