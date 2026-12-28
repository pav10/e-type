"""Enumerate all S-equivariant anti-isometries D(L_P)_2 -> D(L_Q)_2  (PLAN_stage3 §5g).

Morita: S-maps D_P -> D_Q  <->  Hecke maps X: D_P^y -> D_Q^y (Hecke operators u·s, s over the 20 double cosets).
For v, w y-fixed, b(s1 v, s2 w) = b(v, s w) with s in the double coset of s1^-1 s2, and q(s v) = q(v); so X~ is an
anti-isometry iff  b_Q(Xv, A_s Xw) = -b_P(v, A_s w)  for all s and v, w in a generating set, and
q_Q(Xv) = -q_P(v) on generators (q(v+w) = q(v) + q(w) + 2b(v, w)).  Injectivity follows from non-degeneracy.

Algorithm: Hecke-module generators g_1..g_r of D_P^y (greedy); all elements of D_Q^y as a numpy array;
images of g_1, then g_2, ... are filtered by (i) joint relations (every Hecke relation among the g's must hold for
the images), (ii) self- and cross-pairings.  Returns the list of tuples (y_1..y_r).

Usage: python3 antiiso.py datum idx match s4class"""
import sys, os, json, gzip, itertools, time, collections
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
OP = f'{HERE}/../psl2-7-operator'
sys.path.insert(0, OP); sys.path.insert(0, HERE)
import stage3 as s3
from stage3 import pari, lp, ALL
import glue2 as g2
from fractions import Fraction as Fr

def ydata(D):
    """y-fixed subgroup with Hecke ops (list A, index 0 = identity coset included in DREPS) and forms"""
    uy = (np.eye(D.r, dtype=np.int64) + D.A[0] + D.A[0]@D.A[0])*3
    uy = np.array([[int(uy[a, b]) % D.d[a] for b in range(D.r)] for a in range(D.r)])
    Sy = g2.Sub(D, uy)
    Sy.A = [Sy.op(np.array([[int(x) % D.d[a] for x in row] for a, row in enumerate(uy@As)])) for As in D.A[1:]]
    G = Sy.gens                                                       # D-coords, r x k
    Bp = pari.matrix(D.r, Sy.k, [int(G[i, j]) for i in range(D.r) for j in range(Sy.k)])
    B0 = Bp.mattranspose()*D.B*Bp                                     # exact rational Gram of generator lifts
    k = Sy.k
    # integer data: 16*B0 mod 16 (b mod 1 -> 16 b mod 16 ; q mod 2 -> 16 q mod 32 on the diagonal)
    den = int(pari.denominator(B0)); assert 16 % den == 0, den
    Sy.B16 = np.array([[int((B0[i, j]*16) % 32) for j in range(k)] for i in range(k)], dtype=np.int64)   # only mod 32 matters
    return Sy

def elements(Sy):
    return np.array(list(itertools.product(*[range(d) for d in Sy.d])), dtype=np.int64)

def red(Sy, X):                                                     # reduce rows (elements) mod d
    return X % np.array(Sy.d, dtype=np.int64)

def bvals(Sy, V, W, s):
    """16 b(v, A_s w) mod 16 for rows v of V, w of W (same length)"""
    AW = red(Sy, W@Sy.A[s].T)
    return np.einsum('ij,jk,ik->i', V, Sy.B16, AW) % 16
def qvals(Sy, V):
    """16 q(v) mod 32"""
    return np.einsum('ij,jk,ik->i', V, Sy.B16, V) % 32

def relations(Sy, gens_idx_vecs):
    """Z/8-module of relations (c_{g,s}) with sum_g sum_s c A_s g = 0 in D^y; returns generators (list of arrays)"""
    cols = []
    for g in gens_idx_vecs:
        for s in range(len(Sy.A)): cols.append(red(Sy, (Sy.A[s]@g)[None, :])[0])
    M = np.array(cols, dtype=np.int64).T                               # k x (#g * #s), entries mod d_row
    rows = [(M[i]*(8//Sy.d[i])) % 8 for i in range(Sy.k)]              # scale row i to mod 8
    return g2.kernel_mod8(rows), len(Sy.A)

def submodule_size(Sy, g):
    cols = [red(Sy, (Sy.A[s]@g)[None, :])[0] for s in range(len(Sy.A))]
    sub = g2.Sub.__new__(g2.Sub)
    H = pari.mathnf(pari.matconcat([pari.matrix(Sy.k, len(cols), [int(c[i]) for i in range(Sy.k) for c in cols]),
                                    pari.matdiagonal(pari.vector(Sy.k, Sy.d))]))
    tot = int(np.prod(Sy.d)); return tot // abs(int(pari.matdet(H)))

def module_gens(Sy):
    """greedy Hecke-module generators of D^y (as element vectors)"""
    E = elements(Sy); tot = int(np.prod(Sy.d)); gens = []
    def size_of(gl):
        cols = [red(Sy, (Sy.A[s]@g)[None, :])[0] for g in gl for s in range(len(Sy.A))]
        H = pari.mathnf(pari.matconcat([pari.matrix(Sy.k, len(cols), [int(c[i]) for i in range(Sy.k) for c in cols]),
                                        pari.matdiagonal(pari.vector(Sy.k, Sy.d))]))
        return tot // abs(int(pari.matdet(H)))
    cur = 1
    rng = np.random.default_rng(1)
    while cur < tot:
        best = None
        for t in rng.choice(len(E), size=min(400, len(E)), replace=False):
            sz = size_of(gens + [E[t]])
            if best is None or sz > best[0]: best = (sz, E[t])
        gens.append(best[1]); cur = best[0]
    return gens

def enumerate_antiiso(SP, SQ, log=print, sign=-1):
    gP = module_gens(SP); r = len(gP)
    log(f'  D_P^y = {SP.d}: {r} Hecke generators; D_Q^y = {SQ.d}')
    EQ = elements(SQ); ns = len(SP.A)
    # target values
    tq = [(sign*int(qvals(SP, g[None, :])[0])) % 32 for g in gP]
    sols = [()]
    for j in range(r):
        # joint relations among g_1..g_{j+1}
        rel, _ = relations(SP, gP[:j + 1])
        new = []
        # filter candidates for y_j by self conditions (vectorised over all of D_Q^y)
        mask = qvals(SQ, EQ) == tq[j]
        for s in range(ns):
            tb = (sign*int(bvals(SP, gP[j][None, :], gP[j][None, :], s)[0])) % 16
            mask &= bvals(SQ, EQ, EQ, s) == tb
        C = EQ[mask]
        log(f'   generator {j+1}: {len(C)} self-consistent images (of {len(EQ)})')
        for prev in sols:
            Cm = np.ones(len(C), dtype=bool)
            for i, yi in enumerate(prev):                                 # cross pairings with earlier images
                for s in range(ns):
                    tb = (sign*int(bvals(SP, gP[i][None, :], gP[j][None, :], s)[0])) % 16
                    Cm &= bvals(SQ, np.repeat(yi[None, :], len(C), 0), C, s) == tb
            for y in C[Cm]:
                ys = list(prev) + [y]
                ok = True
                for c in rel:                                             # relations must map to 0
                    v = np.zeros(SQ.k, dtype=np.int64)
                    for gi in range(j + 1):
                        for s in range(ns):
                            cc = int(c[gi*ns + s])
                            if cc: v += cc*(SQ.A[s]@ys[gi])
                    if (red(SQ, v[None, :])[0] != 0).any(): ok = False; break
                if ok: new.append(tuple(ys))
        sols = new
        log(f'   after generator {j+1}: {len(sols)} partial anti-isometries')
        if not sols: break
    return gP, sols

def main():
    datum, idx, mi, ci = (int(x) for x in sys.argv[1:5])
    pari.allocatemem(4*10**9)
    import glue2_search as GS
    st, nP = GS.setup(datum, idx, mi, ci)
    gens = [ALL.index(g) for g in [lp.Yg] + [ALL[i] for i in s3.DREPS]]
    n = st.n
    def part(M, a, b): return pari.matrix(b - a, b - a, [M[i, j] for i in range(a, b) for j in range(a, b)])
    GP = part(st.B, 0, nP); GQ = part(st.B, nP, n)
    DP = g2.Disc(GP, [part(st.act[g], 0, nP) for g in gens]); DQ = g2.Disc(GQ, [part(st.act[g], nP, n) for g in gens])
    SP, SQ = ydata(DP), ydata(DQ)
    if '--selftest' in sys.argv:
        t0 = time.time(); gP, sols = enumerate_antiiso(SP, SP, sign=1)
        print(f'self-test: {len(sols)} S-isometries of D_P (identity must be among them) ({time.time()-t0:.0f}s)', flush=True)
        print('identity found:', any(all((y == g).all() for y, g in zip(t, gP)) for t in sols)); return
    t0 = time.time(); gP, sols = enumerate_antiiso(SP, SQ)
    print(f'({datum},{idx}) match {mi} S4-class {ci}: {len(sols)} S-anti-isometries ({time.time()-t0:.0f}s)', flush=True)
    os.makedirs(f'{HERE}/data_assembly', exist_ok=True)
    json.dump(dict(gP=[g.tolist() for g in gP], sols=[[y.tolist() for y in t] for t in sols[:200000]], n=len(sols)),
              open(f'{HERE}/data_assembly/anti_{datum}_{idx}_{mi}_{ci}.json', 'w'))

if __name__ == '__main__':
    main()
