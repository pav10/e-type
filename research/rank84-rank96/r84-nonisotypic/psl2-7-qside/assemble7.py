"""Exact 7-glue obstruction for a matched (L_P, W, M)  (PLAN_stage3 §5e).

L contains, for each 7-glue class (c, φc) with trivial 2-component, the whole coset (c + L_P) + (φc + L_Q), so
    N_P(c) + N_Q(φc) >= 16  for all c ≠ 0,       q_P(c) + q_Q(φc) ≡ 0 (mod 2),
where N_X(c) = min norm in the coset c of L_X inside L_X + (L_X^#)_7 and q = norm mod 2.  φ is a bijection of
F_7^6 \\ 0 preserving these.  Pigeonhole per q-class r: for every threshold x,
    #{c : q_P = r, N_P < 16 - x} + #{d : q_Q = -r, N_Q <= x - ...}  must fit; we use the exact bipartite form:
    sort P-cosets of class r by N_P ascending, Q-cosets of class -r by N_Q ascending; a valid bijection exists only if
    the 'greedy' Hall condition holds: for each t, #{c : N_P(c) < 16 - s_t} <= #{d : N_Q(d) >= s_t} ... (see hall()).
Outputs per pair: sizes, the worst Hall slack, verdict DEAD / ALIVE(7-glue).

Usage: python3 assemble7.py datum idx [match_numbers...|all]"""
import sys, os, json, gzip, collections, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
OP = f'{HERE}/../psl2-7-operator'
sys.path.insert(0, OP)
import stage3 as s3
from stage3 import pari, lp, ALL
from fractions import Fraction as Fr

def p_dual(G, p):
    n = int(pari.matsize(G)[0]); Gi = G**-1; d = int(pari.denominator(Gi))
    while d % p == 0: d //= p
    B = pari.matconcat([pari.matid(n), d*Gi]); den = pari.denominator(B)
    return pari.mathnf(B*den)/den

def coset_data(G, bound=Fr(16), p=7):
    """for even lattice with Gram G: returns (labels->(q mod 2, min norm < bound)), all q-classes sizes, basis info.
    Labels: coordinates in a fixed F_p basis of D_p (assumed elementary abelian)."""
    n = int(pari.matsize(G)[0]); Hb = p_dual(G, p)
    den = int(pari.denominator(Hb)); assert den == p, f'D_{p} not elementary (denominator {den})'
    # basis of D_p: columns of p*Hb mod p span a subspace of F_p^n; choose pivot rows
    Y = np.array([[int((p*Hb[i, j]) % p) for j in range(n)] for i in range(n)], dtype=np.int64)
    # row-reduce columns of Y to get a basis g_1..g_r (as F_p vectors) and a coordinate map
    M = pari.matker(pari.Mod(1, p)*0 + pari.matrix(n, n, [int(x) for x in Y.flatten()])*pari.Mod(1, p)) if False else None
    Ym = pari.matrix(n, n, [int(x) for x in Y.flatten()])*pari.Mod(1, p)
    Im = pari.matimage(Ym); r = int(pari.matsize(Im)[1])
    Iml = pari.lift(Im)
    piv = pari.matindexrank(Ym)                         # [rows, cols]
    rows = [int(x) - 1 for x in piv[0]]
    # coordinates of v (F_p^n, in Im) = solve Im c = v using pivot rows
    Asub = pari.matrix(r, r, [Iml[i, j] for i in rows for j in range(r)])*pari.Mod(1, p); Asi = pari.lift(Asub**-1)
    Asi = np.array([[int(Asi[i, j]) for j in range(r)] for i in range(r)], dtype=np.int64)
    def label(vec_p):                                   # vec_p: numpy int vector (p*y mod p) of length n
        return tuple(int(x) for x in (Asi@vec_p[rows]) % p)
    # Gram of generators: g_j = Im column j / p (in L-coords) -> q(sum c_j g_j) = c^T B c mod 2
    Gb = pari.matrix(n, r, [Iml[i, j] for i in range(n) for j in range(r)])/p
    Bq = Gb.mattranspose()*G*Gb                          # entries in (1/p)Z; q mod 2 uses diagonal mod 2, off-diag mod 1
    # short vectors of L + D_p below bound
    GH = Hb.mattranspose()*G*Hb; dg = int(pari.denominator(GH))
    U = pari.qflllgram(GH*dg); GHr = U.mattranspose()*GH*U; Hr = Hb*U
    t0 = time.time()
    sv = pari.qfminim(GHr*dg, int(bound*dg) - (1 if (bound*dg).denominator == 1 else 0))
    V = sv[2]; nv = int(pari.matsize(V)[1])
    Vn = np.array([[int(V[i, j]) for j in range(nv)] for i in range(n)], dtype=object) if nv else np.zeros((n, 0), dtype=object)
    Hn = np.array([[int(p*Hr[i, j]) for j in range(n)] for i in range(n)], dtype=object)    # p*Hr integral
    Gd = np.array([[int(GHr[i, j]*dg) for j in range(n)] for i in range(n)], dtype=object)
    out = {}
    for j in range(nv):
        v = Vn[:, j]; nr = Fr(int(v@Gd@v), dg)
        yp = np.array([int(x) % p for x in Hn@v], dtype=np.int64)
        lab = label(yp)
        if not any(lab): continue
        for sg in (1, -1):
            l2 = tuple((sg*x) % p for x in lab)
            if l2 not in out or nr < out[l2]: out[l2] = nr
    # q-class of every nonzero class
    Bn = np.array([[Fr(int(pari.numerator(Bq[i, j])), int(pari.denominator(Bq[i, j]))) for j in range(r)] for i in range(r)], dtype=object)
    return out, Bn, r, nv, time.time() - t0

def qval(Bn, c, p=7):
    c = np.array(c, dtype=object); x = c@Bn@c
    return Fr(x.numerator % (2*x.denominator), x.denominator)

def all_q(Bn, r, p=7):
    """q mod 2 for all nonzero classes (vectorised over F_p^r with numerators)"""
    import itertools
    den = 1
    for row in Bn:
        for x in row: den = np.lcm(den, x.denominator)
    Bi = np.array([[int(x*den) for x in row] for row in Bn], dtype=np.int64)
    C = np.array(list(itertools.product(range(p), repeat=r)), dtype=np.int64)[1:]
    num = np.einsum('ij,jk,ik->i', C, Bi, C) % (2*den)
    return C, num, den

def hall(NP, NQ, qP, qQ, Cq, Pnum, Qnum, den):
    """Threshold bipartite graph per q-class: c -> d allowed iff N_P(c) + N_Q(d) >= 16 (non-short cosets count
    as >= 16).  A perfect matching exists iff for every tau > 0:
        #{c : N_P(c) <= 16 - tau} <= #{d : N_Q(d) >= tau}     (nested neighbourhoods), and class sizes agree.
    (Necessary for φ; linearity of φ is ignored.)  Returns min slack and where it occurs."""
    worst = None; detail = None
    sizeP = collections.Counter(int(x) for x in Pnum); sizeQ = collections.Counter(int(x) for x in Qnum)
    for rP, cntP in sizeP.items():
        rQ = (-rP) % (2*den); nQ = sizeQ[rQ]
        if nQ != cntP: return -10**9, ('class sizes differ', rP, cntP, nQ)
        Pvals = [v for c, v in NP.items() if qP[c] == rP]
        Qvals = sorted(v for d, v in NQ.items() if qQ[d] == rQ)
        for tau in sorted(set(16 - v for v in Pvals)):
            if tau <= 0: continue        # (P cosets not listed have N_P >= boundP and are unconstrained by listed Q)
            a = sum(1 for v in Pvals if v <= 16 - tau)
            b = nQ - sum(1 for v in Qvals if v < tau)
            if worst is None or b - a < worst: worst = b - a; detail = (rP, str(tau), a, b)
    return (worst if worst is not None else 0), detail

def build_LP(datum, idx):
    cl = [c for c in json.load(open(f'{OP}/data_k0/k0_classes.json')) if c['survives']]
    T = np.array(cl[datum]['T'], dtype=np.int64)
    st = s3.Setup(np.eye(12, dtype=np.int64), T.T.copy())
    cand = json.load(open(f'{OP}/data_stage3/k0_{datum}.json'))['candidates'][idx]
    Xb = pari(cand['basis']); return Xb.mattranspose()*st.B*Xb

def build_LQ(m):
    sys.argv_backup = sys.argv
    import qpairs
    GM = pari(m['GM']); Wb = pari(m['Wb'])
    return qpairs.LQ_gram(GM, Wb)

def main():
    datum, idx = int(sys.argv[1]), int(sys.argv[2])
    qp = json.load(gzip.open(f'{HERE}/data_wenum/qpairs.json.gz'))['matches'].get(f'{datum},{idx}', [])
    sel = range(len(qp)) if (len(sys.argv) < 4 or sys.argv[3] == 'all') else [int(x) for x in sys.argv[3:] if x.isdigit()]
    pari.allocatemem(4*10**9)
    GL = build_LP(datum, idx)
    # P side: only cosets with N_P < 16 - (min over all Q-cosets) can constrain; min N_Q >= 6/7 * 8 = 48/7 always
    # (A6^#-coset minimum 6/7 times min W >= 8 bounds every nonzero class of D(L_Q)_7 from below? -- we use the
    #  measured minimum over the matches, and fall back to 0 if a match has smaller N_Q).
    boundP = Fr(int(sys.argv[sys.argv.index('--boundP') + 1])) if '--boundP' in sys.argv else Fr(16) - Fr(48, 7)
    NP, BP, rP, nvP, tP = coset_data(GL, bound=boundP)
    CP, PnumP, denP = all_q(BP, rP)
    qP = {tuple(int(x) for x in c): int(v) for c, v in zip(CP, PnumP)}
    print(f'L_P ({datum},{idx}): D_7 rank {rP}, {nvP} short vectors ({tP:.0f}s), {len(NP)} short cosets; '
          f'N_P values {sorted(collections.Counter(str(v) for v in NP.values()).items())[:8]}', flush=True)
    res = []
    for mi in sel:
        GQ = build_LQ(qp[mi])
        minP = min(NP.values()) if NP else boundP
        NQ, BQ, rQ, nvQ, tQ = coset_data(GQ, bound=16 - minP)
        if NQ and min(NQ.values()) < Fr(16) - boundP:
            print('  !! a Q coset below 16 - boundP: P bound too small, verdict not valid', flush=True)
        CQ, PnumQ, denQ = all_q(BQ, rQ)
        assert denQ == denP
        qQ = {tuple(int(x) for x in c): int(v) for c, v in zip(CQ, PnumQ)}
        w, det = hall(NP, NQ, qP, qQ, None, PnumP, PnumQ, denP)
        # expected number of violated pairs for a uniformly random anti-isometry (per class, uniform on the class)
        sizeQ = collections.Counter(int(x) for x in PnumQ); E = 0.0
        byQ = collections.defaultdict(list)
        for d, v in NQ.items(): byQ[qQ[d]].append(float(v))
        for c, v in NP.items():
            rQ = (-qP[c]) % (2*denP); E += sum(1 for u in byQ[rQ] if float(v) + u < 16) / sizeQ[rQ]
        print(f'     expected violations for random φ: {E:.1f}  (=> P(no violation) ~ exp(-E))', flush=True)
        verdict = 'DEAD' if w < 0 else 'alive'
        print(f'  match {mi} (k={qp[mi]["k"]}): {nvQ} short Q vectors, {len(NQ)} short Q cosets, '
              f'N_Q min {min(NQ.values()) if NQ else None}; Hall slack {w} at {det} -> {verdict}', flush=True)
        res.append(dict(match=mi, k=qp[mi]['k'], slack=w, verdict=verdict, nshortQ=len(NQ)))
    os.makedirs(f'{HERE}/data_assembly', exist_ok=True)
    json.dump(dict(datum=datum, idx=idx, nshortP=len(NP), results=res), open(f'{HERE}/data_assembly/a7_{datum}_{idx}.json', 'w'))

if __name__ == '__main__':
    main()
