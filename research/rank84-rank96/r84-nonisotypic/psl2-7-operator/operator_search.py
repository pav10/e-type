"""Step B (PLAN 8.46): for which (t,d,k) does Coxeter-Todd K carry an operator T with
   T integral, self-adjoint, T y = y^-1 T  (y of order 3 in Aut K, fixed rank 12-2k),
   T = 7 (rank t), -1 (rank d) on N = K^y,  T^2 = 7 on R = K cap ker(1+y+y^2),
   and q(x) = 7|x|^2 - (x,Tx) >= 8 for x in K outside the 7-eigenspace.
Complete enumeration per conjugacy class of y (classes from aut_classes.g -> classes.json).
Row-vector convention throughout: x -> x*M.
Usage: python3 operator_search.py K   (K in 2,3,4,5; default 3 4 5)"""
import json, sys, itertools, time, collections
import numpy as np
import cypari2
pari = cypari2.Pari(); pari.allocatemem(4*10**9, silent=True)
HERE = __file__.rsplit('/', 1)[0] if '/' in __file__ else '.'
B = json.load(open(f'{HERE}/gram.json')); YS = json.load(open(f'{HERE}/classes.json'))
Bn = np.array(B, dtype=object)
def M(A): return pari.matrix(len(A), len(A[0]), [int(x) for r in A for x in r])
def L(m):  # pari matrix -> list of lists
    r, c = int(pari.matsize(m)[0]), int(pari.matsize(m)[1])
    return [[int(m[i, j]) for j in range(c)] for i in range(r)]
Bm = M(B)
def short(G, bound):
    """all nonzero v (one of +-v) with v G v^T <= bound, as list of (norm, vec)"""
    if bound <= 0: return []
    v = pari("(G,b)->qfminim(G,b)[3]")(G, bound)
    n = int(pari.matsize(v)[1]); r = int(pari.matsize(v)[0])
    out = []
    for j in range(n):
        w = [int(v[i, j]) for i in range(r)]
        out.append(w)
    return out
def gram(X, G): return X*G*X.mattranspose()
def lll_basis(Bas):
    G = gram(Bas, Bm); U = pari.qflllgram(G)
    return U.mattranspose()*Bas
# ---------------------------------------------------------------- T_N
def enum_TN(N):
    """all integral self-adjoint X on N with X^2 = 16; returns list of (t, T_N matrix in N coords)."""
    n = int(pari.matsize(N)[0]); G = gram(N, Bm); Gl = L(G)
    vecs = collections.defaultdict(list)
    for w in short(G, 16*max(Gl[i][i] for i in range(n))):
        for s in (w, [-a for a in w]):
            nn = sum(s[a]*Gl[a][b]*s[b] for a in range(n) for b in range(n))
            vecs[nn].append(s)
    Gnp = np.array(Gl, dtype=np.int64)
    C = {nn: np.array(v, dtype=np.int64) for nn, v in vecs.items()}
    CG = {nn: c@Gnp for nn, c in C.items()}
    sols = []
    def rec(rows):
        i = len(rows)
        if i == n:
            X = np.array(rows, dtype=np.int64)
            if (X@Gnp == Gnp@X.T).all() and (X@X == 16*np.eye(n, dtype=np.int64)).all(): sols.append(X)
            return
        nn = 16*Gl[i][i]
        if nn not in C: return
        c, cg = C[nn], CG[nn]
        mask = np.ones(len(c), dtype=bool)
        if PRUNE:   # q = (4I - X)G on N ; q(e_i) in {0} or >= 8
            qi = 4*Gl[i][i] - cg[:, i]
            mask &= (qi == 0) | (qi >= 8)
        for j, r in enumerate(rows):
            # (r_j, r_i) = 16 G_ji ; self-adjoint: (r_i, e_j) = (e_i, r_j)
            mask &= (cg@r == 16*Gl[j][i]) & (cg[:, j] == (r@Gnp)[i])
            if PRUNE:
                qj = 4*Gl[j][j] - (r@Gnp)[j]; qij = 4*Gl[i][j] - cg[:, j]
                for sgn in (1, -1):
                    v = qi + qj + 2*sgn*qij
                    mask &= (v == 0) | (v >= 8)
                mask &= qi*qj - qij*qij >= 0
        for s in c[mask]: rec(rows+[s])
    rec([])
    out = []
    for X in sols:
        tr = int(np.trace(X)); t = (tr//4 + n)//2   # tr X = 4(t-d), t+d=n
        out.append((t, X + 3*np.eye(n, dtype=np.int64)))
    return out
# ---------------------------------------------------------------- T_R
def F7_subspaces(k):
    """all subspaces of F_7^k as RREF row lists"""
    for j in range(k+1):
        for piv in itertools.combinations(range(k), j):
            free = [(r, c) for r in range(j) for c in range(k) if c > piv[r] and c not in piv]
            for vals in itertools.product(range(7), repeat=len(free)):
                Mx = [[0]*k for _ in range(j)]
                for r in range(j): Mx[r][piv[r]] = 1
                for (r, c), v in zip(free, vals): Mx[r][c] = v
                yield Mx
def enum_TR(R, yR):
    """all integral semilinear self-adjoint T on R with T^2 = 7 (R coords)."""
    m = int(pari.matsize(R)[0]); k = m//2; G = gram(R, Bm); Gl = L(G)
    I = pari.matid(m); y = yR; y2 = y*y
    minR = int(pari.qfminim(G, 0, 0)[1]) if False else int(pari("(G)->qfminim(G,,0,2)[2]")(G).round())
    # U_pi (killed by pi=3+y) = rowspace (3+y^2) mod 7 ; U_pibar = rowspace (3+y) mod 7
    def rowbasis_mod7(Mt):
        H = pari.matker(pari.Mod(1,7)*Mt.mattranspose()) # not used
    Upi = pari.lift(pari.matimage(pari.Mod(1,7)*((3*I+y2).mattranspose()))).mattranspose()
    Upb = pari.lift(pari.matimage(pari.Mod(1,7)*((3*I+y).mattranspose()))).mattranspose()
    assert int(pari.matsize(Upi)[0]) == k and int(pari.matsize(Upb)[0]) == k
    Upi_l = np.array(L(Upi), dtype=np.int64); Upb_l = np.array(L(Upb), dtype=np.int64); Gnp = np.array(Gl, dtype=np.int64)
    Pair = (Upi_l@Gnp@Upb_l.T) % 7      # k x k pairing matrix
    survivors = []; count = 0
    for A in F7_subspaces(k):
        count += 1
        Ap = (np.array(A, dtype=np.int64).reshape(-1, k)@Upi_l) % 7 if A else np.zeros((0, m), dtype=np.int64)
        # B' = {b in Upb : (a,b)=0 for a in A'} : coefficient vectors c with (A Pair) c = 0
        if A:
            C = pari.lift(pari.matker(pari.Mod(1,7)*M((np.array(A)@Pair % 7).tolist())))
            C = np.array(L(C), dtype=np.int64).T if int(pari.matsize(C)[1]) else np.zeros((0, k), dtype=np.int64)
        else:
            C = np.eye(k, dtype=np.int64)
        Bp = (C@Upb_l) % 7 if len(C) else np.zeros((0, m), dtype=np.int64)
        gens = np.vstack([Ap, Bp, 7*np.eye(m, dtype=np.int64)])
        S = pari.mathnf(M(gens.T.tolist()))           # columns = basis
        S = S.mattranspose()
        GS = gram(S, G)
        if int(pari.matdet(GS)) != int(pari.matdet(G))*7**(2*k): raise Exception('index')
        # min filter: need min(S) = 7 minR
        if int(pari.matsize(pari("(G,b)->qfminim(G,b,1)[3]")(GS, 7*minR-1))[1]) > 0: continue
        survivors.append(S)
    sols = []
    if not survivors: return sols, count, 0, minR
    # Z[omega]-basis of R: f_1..f_k with {f_i, f_i y} unimodular
    sv = [np.array(w, dtype=np.int64) for w in short(G, minR+2)]
    ynp = np.array(L(y), dtype=np.int64); y2np = ynp@ynp
    basis = None
    rng = np.random.default_rng(0)
    for trial in range(20000):
        idx = rng.choice(len(sv), k, replace=False)
        F = np.array([sv[i] for i in idx])
        Z = np.vstack([F, F@ynp])
        if abs(round(np.linalg.det(Z.astype(float)))) == 1: basis = F; break
    assert basis is not None, 'no Z[w]-basis found'
    F = basis; fn = [int(f@Gnp@f) for f in F]
    Z = np.vstack([F, F@ynp]); Zi = np.round(np.linalg.inv(Z.astype(float))).astype(np.int64)
    assert (Zi@Z == np.eye(m, dtype=np.int64)).all()
    for S in survivors:
        Snp = np.array(L(S), dtype=np.int64); GS = Snp@Gnp@Snp.T
        cand = collections.defaultdict(list)
        for w in short(M(GS.tolist()), 7*max(fn)):
            for s in (np.array(w, dtype=np.int64), -np.array(w, dtype=np.int64)):
                v = s@Snp; cand[int(v@Gnp@v)].append(v)
        CA = {nn: np.array(v, dtype=np.int64) for nn, v in cand.items()}
        # forward checking: level i candidates (images of f_i), pre-filtered by the conditions involving f_i alone;
        # choosing s_i then filters every later level by the four conditions pairing levels i and l
        lev = []
        for i in range(k):
            fi = F[i]; c = CA.get(7*fn[i])
            if c is None: lev = None; break
            cG = c@Gnp; cy2 = c@y2np; cy2G = cy2@Gnp
            mask = (cG@(fi@ynp) == cy2G@fi) & (np.einsum('ij,ij->i', cG, cy2) == 7*(fi@Gnp@(fi@ynp)))
            lev.append((c[mask], cG[mask], cy2[mask]))
        def rec(chosen, cands):
            i = len(chosen)
            if i == k:
                Ss = np.array(chosen); Tm_rows = np.vstack([Ss, Ss@y2np])   # images of f_i, f_i y
                Tm = Zi@Tm_rows                                                 # x -> x Tm (Z unimodular)
                if (Tm@Gnp == Gnp@Tm.T).all() and (Tm@Tm == 7*np.eye(m, dtype=np.int64)).all() and (ynp@Tm == Tm@y2np).all():
                    sols.append(Tm)
                return
            c, cG, cy2 = cands[i]
            fi = F[i]
            for idx in range(len(c)):
                s = c[idx]; sG = cG[idx]; sy2 = cy2[idx]
                nxt = list(cands); ok = True
                for l in range(i+1, k):
                    cl, clG, cly2 = cands[l]; fl = F[l]
                    # conditions of the original rec for the pair (j, i') = (i, l)
                    msk = ((clG@s == 7*(fl@Gnp@fi)) & (clG@(s@y2np) == 7*(fl@Gnp@(fi@ynp)))
                           & (clG@fi == fl@Gnp@s) & (clG@(fi@ynp) == fl@Gnp@(s@y2np)))
                    if not msk.any(): ok = False; break
                    nxt[l] = (cl[msk], clG[msk], cly2[msk])
                if ok: rec(chosen+[s], nxt)
        if lev is not None: rec([], lev)
    return sols, count, len(survivors), minR
# ---------------------------------------------------------------- glue + q
def qmin(T):
    I = pari.matid(12); Q = (7*I - T)*Bm
    KT = pari.qflllgram(Q, 4); ker, img = KT[0], KT[1]; nk = int(pari.matsize(ker)[1])
    if nk == 12: return None
    G = img.mattranspose()*Q*img
    return int(pari("(G)->my(R=qflllgram(G),H=R~*G*R,b=vecmin(vector(#H,i,H[i,i])),v=qfminim(H,b-1,,2)[3]); if(#v==0,b,vecmin(apply(w->qfeval(H,w),Vec(v))))")(G))
def run(kwant):
    report = []
    for ci, cl in enumerate(YS):
        y = M(cl['y']); I = pari.matid(12)
        N = pari.matkerint((y-I).mattranspose()).mattranspose()
        R = pari.matkerint((I+y+y*y).mattranspose()).mattranspose()
        nN = 0 if (N is None or len(N) == 0) else int(pari.matsize(N)[0]); k = (12-nN)//2
        if k != kwant: continue
        t0 = time.time()
        N = lll_basis(N); R = lll_basis(R)
        yR = R*y*R**-1 if False else pari.matsolve(R.mattranspose(), (R*y).mattranspose()).mattranspose()
        TN = enum_TN(N)
        tN = collections.Counter(t for t, _ in TN)
        print(f'class {ci} k={k}: {len(TN)} T_N, t-distribution {dict(sorted(tN.items()))}  ({time.time()-t0:.0f}s)', flush=True)
        TR, nsub, nsurv, minR = enum_TR(R, yR)
        print(f'   R: min {minR}, {nsub} Lagrangians, {nsurv} with min 7*min(R), {len(TR)} operators T_R ({time.time()-t0:.0f}s)', flush=True)
        C = pari.matconcat([N.mattranspose(), R.mattranspose()]).mattranspose()
        Ci = C**-1
        den = int(pari.denominator(Ci)); assert den == 3
        Cin = np.array(L(den*Ci), dtype=np.int64)          # rows: K basis in (N|R) coords, times 3
        GN = np.array(L(gram(N, Bm)), dtype=np.int64); GR = np.array(L(gram(R, Bm)), dtype=np.int64)
        def form_min(Q):   # min of PSD integral form Q (numpy) off its kernel
            Qp = M(Q.tolist()); KT = pari.qflllgram(Qp, 4); img = KT[1]
            if int(pari.matsize(img)[1]) == 0: return None
            Gm = img.mattranspose()*Qp*img
            return int(pari("(G)->my(R=qflllgram(G),H=R~*G*R,b=vecmin(vector(#H,i,H[i,i])),v=qfminim(H,b-1,,2)[3]); if(#v==0,b,vecmin(apply(w->qfeval(H,w),Vec(v))))")(Gm))
        # glue map phi: residue of N-part (3*coords mod 3) -> residue of R-part
        phi = {}
        for g in itertools.product(range(3), repeat=len(Cin)):
            v = (np.array(g)@Cin) % 3
            phi[tuple(v[:nN])] = tuple(v[nN:])
        gens = Cin
        TNq = []
        for t, A in TN:
            mq = None if NOQ else form_min((7*np.eye(nN, dtype=np.int64)-A)@GN)
            if NOQ or mq is None or mq >= 8: TNq.append((t, A, mq))
        TRq = []
        for Bt in TR:
            mq = 0 if NOQ else form_min((7*np.eye(2*k, dtype=np.int64)-Bt)@GR)
            if NOQ or mq >= 8: TRq.append(Bt)
        print(f'   q>=8 on N: {len(TNq)} T_N {dict(sorted(collections.Counter(t for t,_,_ in TNq).items()))}; q>=8 on R: {len(TRq)} T_R', flush=True)
        keyR = collections.defaultdict(list)
        for Bt in TRq:
            keyR[tuple(tuple(((g[nN:]@Bt) % 3).tolist()) for g in gens)].append(Bt)
        found = collections.defaultdict(list); nmatch = collections.Counter()
        for t, A, mq in TNq:
            key = []
            for g in gens:
                rN = tuple(((g[:nN]@A) % 3).tolist())
                if rN not in phi: key = None; break
                key.append(phi[rN])
            if key is None: continue
            for Bt in keyR.get(tuple(key), []):
                nmatch[t] += 1
                if NOQ: continue
                if len(found[t]) >= 50 and any(q is not None and q >= 8 for q in found[t]): continue
                D = np.zeros((12, 12), dtype=np.int64); D[:nN, :nN] = A; D[nN:, nN:] = Bt
                T = Ci*M(D.tolist())*C
                assert pari.denominator(T) == 1 and T*Bm == Bm*T.mattranspose()
                found[t].append(qmin(T))
        print(f'   glue-compatible pairs per t: {dict(sorted(nmatch.items()))}', flush=True)
        for t in sorted(set(list(tN) + list(found))):
            qs = found.get(t, []); qs_n = nmatch.get(t, 0)
            print(f'   t={t} d={12-2*k-t}: {qs_n} glued operators ({len(qs)} q-tested); q-min values {dict(sorted(collections.Counter(qs).items()))}', flush=True)
            report.append(dict(cls=ci, k=k, t=t, d=12-2*k-t, nTN=tN.get(t, 0), nTR=len(TR), glued=qs_n, qtested=len(qs),
                               glued_q_ge_8=sum(1 for q in qs if q is not None and q >= 8), qvalues=sorted(set(q for q in qs if q is not None))))
    return report
NOQ = '--noq' in sys.argv
PRUNE = '--prune' in sys.argv and not NOQ
if __name__ == '__main__':
    ks = [int(a) for a in sys.argv[1:] if a[0] != '-'] or [3, 4, 5]
    allr = []
    for k in ks:
        r = run(k); allr += r
        json.dump(r, open(f'{HERE}/result_k{k}' + ('_noq' if NOQ else '') + '.json', 'w'), indent=1)
