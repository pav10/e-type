"""Stage 3 (PLAN_stage34.md B3): S-stable even overlattices L_P of Lambda_P of 2-power index, for a datum (y, T).

Facts used (PLAN_stage34 A3; proofs in psl2-7-build/README "Stage 3"):
* 7 is a unit at 2, so eps = N_P/7 is an idempotent of Z_2 S, and eps L_P = L_P^P = F = sqrt7 K is fixed by the datum.
  Hence eps D = 0 for D = (Lambda_P^# / Lambda_P)_2, and all composition factors of D (and of every glue module) are
  3 or 3bar: the F_2 S-simples with P-fixed vectors (1 and 8) cannot occur.
* h = (1+y+y^2)/3 (1-eps) is a full idempotent for modules with composition factors 3, 3bar (h.1 = 0, dim h.3 = 1).
  So S-submodules I of D <-> Hecke-submodules of D^y (I -> I^y, J -> Z S J).  A minimal S-overlattice step is
  L' -> L' + Z S v with v a common eigenvector of the Hecke operators u s (u = 1+y+y^2 mod 2) on (D^y)[2], isotropic:
  q(v) = 0 mod 2 and b(v, s v) = 0 mod 1 for all s in S.  Every overlattice is reached by a chain of minimal steps.
* Pruning: L' must be even with minimum >= 16 (L has minimum 16; overlattices only lose minimum, so a pruned L' has
  no admissible overlattice).  L' is reported as a candidate L_P when log2 |D(L')| <= 18a + 12b (A8).
Depth-first search, deduplicated by the HNF of L' in Lambda_P coordinates.

Usage: python3 stage3.py <index into data_k0/k0_classes.json survivors>   (k = 0 data, y = 1)"""
import sys, os, json, time, collections
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)) + '/../psl2-7-build')
import lambda_p as lp
from lambda_p import pari
HERE = os.path.dirname(os.path.abspath(__file__))
M_ = lambda a: pari.matrix(len(a), len(a[0]), [int(x) for r in a for x in r])

coset_of = {}
for a, g in enumerate(lp.cos):
    for p in lp.Pset: coset_of[lp.mul(g, p)] = a
def block_perm(s): return [coset_of[lp.mul(s, g)] for g in lp.cos]
ALL = sorted(lp.S)
_C = [lp.E_, lp.Yg, lp.mul(lp.Yg, lp.Yg)]
DREPS = []; _seen = set()
for g in ALL:                                   # double coset representatives of C = <y> in S
    if g in _seen: continue
    DREPS.append(ALL.index(g)); _seen.update(lp.mul(a, lp.mul(g, b)) for a in _C for b in _C)

class Setup:
    def __init__(self, Y, T):
        Mg = lp.gram_lambda(Y, T); Mp = M_(Mg.tolist())
        img = pari.qflllgram(Mp, 4)[1]
        self.B = img.mattranspose()*Mp*img; self.n = int(pari.matsize(self.B)[0])
        Bi = self.B**-1; gen = {}
        for g in (lp.Pg, lp.Yg, lp.Wg):
            Pi = np.zeros((288, 288), dtype=np.int64)
            for a, b in enumerate(block_perm(g)): Pi[12*b:12*b+12, 12*a:12*a+12] = np.eye(12, dtype=np.int64)
            X = Bi*(img.mattranspose()*(Mp*(M_(Pi.tolist())*img)))
            assert pari.denominator(X) == 1 and X.mattranspose()*self.B*X == self.B
            gen[g] = X
        # all of S as products (block_perm is a homomorphism S -> Sym(cosets), so X_{gh} = X_g X_h)
        mats = {lp.E_: pari.matid(self.n)}; fr = [lp.E_]
        while fr:
            nf = []
            for h in fr:
                for g, X in gen.items():
                    gh = lp.mul(g, h)
                    if gh not in mats: mats[gh] = X*mats[h]; nf.append(gh)
            fr = nf
        assert len(mats) == 168
        self.act = [mats[s] for s in ALL]
        self.y = self.act[ALL.index(lp.Yg)]
        # centraliser C(Y,T) in Aut(K): acts blockwise on the generators, commutes with S
        B0 = np.array(json.load(open(f'{HERE}/gram.json')), dtype=np.int64)
        A = (T.T + np.eye(12, dtype=np.int64))@B0                  # T given in column convention
        Cq = pari('(a,b)->qfauto([a,b])')(M_(B0.tolist()), M_(A.tolist()))
        self.Corder = int(Cq[0]); self.Cgens = []
        for g in Cq[1]:
            gm = np.array([[int(g[i, j]) for j in range(12)] for i in range(12)], dtype=np.int64)   # column action
            if not ((gm@Y == Y@gm).all() and (gm@T == T@gm).all()): continue
            Gd = np.kron(np.eye(24, dtype=np.int64), gm)
            X = Bi*(img.mattranspose()*(Mp*(M_(Gd.tolist())*img)))
            assert pari.denominator(X) == 1 and X.mattranspose()*self.B*X == self.B
            self.Cgens.append(X)

def f2_rref(A):
    """rows of A (numpy uint8) -> (rref rows, pivots)"""
    A = A.copy() % 2; r = 0; piv = []
    for c in range(A.shape[1]):
        p = next((i for i in range(r, len(A)) if A[i, c]), None)
        if p is None: continue
        A[[r, p]] = A[[p, r]]
        for i in range(len(A)):
            if i != r and A[i, c]: A[i] ^= A[r]
        piv.append(c); r += 1
    return A[:r], piv
def f2_kernel(A):
    """basis (rows) of {x : A x = 0} for A (k x m)"""
    m = A.shape[1]; R, piv = f2_rref(A); free = [c for c in range(m) if c not in piv]; out = []
    for f in free:
        x = np.zeros(m, dtype=np.uint8); x[f] = 1
        for i, c in enumerate(piv): x[c] = R[i, f]
        out.append(x)
    return np.array(out, dtype=np.uint8).reshape(-1, m)

class Node:
    """an S-stable overlattice L' of Lambda_P, basis = columns of Xb (pari, Lambda_P coordinates)"""
    def __init__(self, st, Xb):
        self.st = st; self.Xb = Xb; n = st.n
        self.G = Xb.mattranspose()*st.B*Xb
        Xi = Xb**-1
        self.act = {i: Xi*st.act[i]*Xb for i in DREPS + [ALL.index(lp.Yg)]}
        res = pari.matsnf(self.G, 1); U, V, D = res[0], res[1], res[2]
        self.V = V; self.Vi = V**-1
        self.idx = []; self.ords = []
        for i in range(n):
            d = int(D[i, i]); e = 0
            while d % 2 == 0: d //= 2; e += 1
            if e: self.idx.append(i); self.ords.append(e)
        self.log2D = sum(self.ords)
    def half(self, bits):
        """vector (L' coordinates) sum bits_i 2^(e_i-1) g_i = sum bits_i V e_i / 2"""
        n = self.st.n
        c = pari.matrix(n, 1, [0]*n)
        for b, i in zip(bits, self.idx):
            if b: c[i, 0] = pari('1/2')
        return self.V*c
    def bits_of(self, w):
        c = self.Vi*w
        return np.array([int(pari.lift(pari.Mod(2*c[i, 0], 2))) for i in self.idx], dtype=np.uint8)
    def op(self, X):
        m = len(self.idx); cols = []
        for j in range(m):
            e = np.zeros(m, dtype=np.uint8); e[j] = 1
            cols.append(self.bits_of(X*self.half(e)))
        return np.array(cols, dtype=np.uint8).T
    def candidates(self):
        """isotropic common eigenvectors of the Hecke operators on (D^y)[2]"""
        m = len(self.idx)
        if m == 0: return []
        I = np.eye(m, dtype=np.uint8)
        Ym = self.op(self.act[ALL.index(lp.Yg)])
        Wy = f2_kernel((Ym ^ I) % 2)                     # (D[2])^y, rows
        if len(Wy) == 0: return []
        U = (I ^ Ym ^ ((Ym.astype(int)@Ym) % 2).astype(np.uint8)) % 2   # u = 1 + y + y^2
        spaces = [Wy]
        for i in DREPS:
            A = (U.astype(int)@self.op(self.act[i]).astype(int)) % 2   # Hecke operator u s on D[2]
            new = []
            for Wb in spaces:
                AW = (A.astype(int)@Wb.T.astype(int)) % 2   # images of basis vectors (columns)
                for lam in (0, 1):
                    M = (AW - lam*Wb.T) % 2                   # m x dim ;  want combos c with M c = 0
                    K = f2_kernel(M.astype(np.uint8))
                    if len(K): new.append(((K.astype(int)@Wb.astype(int)) % 2).astype(np.uint8))
            spaces = new
        out = []
        for Wb in spaces:
            d = len(Wb)
            for c in range(1, 2**d):
                bits = np.zeros(m, dtype=np.uint8)
                for j in range(d):
                    if (c >> j) & 1: bits ^= Wb[j]
                w = self.half(bits)
                if self.isotropic(w): out.append(w)
        return out
    def isotropic(self, w):
        G = self.G
        if pari.Mod((w.mattranspose()*G*w)[0, 0], 2) != 0: return False
        for i in DREPS:
            v = (w.mattranspose()*G*(self.act[i]*w))[0, 0]
            if pari.denominator(v) != 1: return False
        return True
    def child(self, w):
        n = self.st.n
        wl = self.Xb*w                                           # Lambda_P coordinates
        gens = pari.matconcat([self.Xb] + [X*wl for X in self.st.act])
        den = pari.denominator(gens)
        H = pari.mathnf(gens*den)/den
        return self.st, H

def min_le14(G):
    R = pari.qflllgram(G); H = R.mattranspose()*G*R
    if min(int(H[i, i]) for i in range(int(pari.matsize(H)[0]))) < 16: return True
    return int(pari.qfminim(H, 14, 0)[0]) > 0

def key(Xb):
    den = pari.denominator(Xb); H = pari.mathnf(Xb*den)
    return (int(den), str(H))

def orbit_keys(st, Xb):
    k0 = key(Xb); out = {k0}; fr = [Xb]
    while fr:
        nf = []
        for X in fr:
            for g in st.Cgens:
                Z = g*X; k = key(Z)
                if k not in out: out.add(k); nf.append(Z)
        fr = nf
    return out
def search(st, bound, log, maxnodes=10**6, dump=None):
    root = Node(st, pari.matid(st.n)); seen = orbit_keys(st, root.Xb); stack = [root]
    found = []; stats = collections.Counter(); t0 = time.time()
    while stack and stats['nodes'] < maxnodes:
        nd = stack.pop(); stats['nodes'] += 1
        if nd.log2D <= bound: found.append(nd); log(f'  CANDIDATE: log2|D| = {nd.log2D}, ords {collections.Counter(nd.ords)}')
        cands = nd.candidates(); stats['cands'] += len(cands)
        for w in cands:
            _, Xb = nd.child(w); k = key(Xb)
            if k in seen: stats['dup'] += 1; continue
            seen |= orbit_keys(st, Xb)
            ch = Node(st, Xb)
            if ch.G != ch.G.mattranspose() or any(int(ch.G[i, i]) % 2 for i in range(st.n)): stats['odd'] += 1; continue
            if min_le14(ch.G): stats['short'] += 1; continue
            stats['kept'] += 1; stack.append(ch)
        if dump and stats['nodes'] % 50 == 1: dump(found, stats, False)
        if stats['nodes'] % 10 == 1:
            log(f'  nodes {stats["nodes"]}, depth-stack {len(stack)}, log2|D| {nd.log2D}, {dict(stats)} ({time.time()-t0:.0f}s)')
    log(f'  done: {dict(stats)}, candidates {len(found)} ({time.time()-t0:.0f}s)')
    if dump: dump(found, stats, not stack)
    return found, stats

if __name__ == '__main__':
    log = lambda s: print(s, flush=True)
    cl = [c for c in json.load(open(f'{HERE}/data_k0/k0_classes.json')) if c['survives']]
    for a in sys.argv[1:]:
        c = cl[int(a)]; T = np.array(c['T'], dtype=np.int64); t = c['t']
        st = Setup(np.eye(12, dtype=np.int64), T.T.copy())
        root = Node(st, pari.matid(st.n))
        bound = 12*t                        # k = 0: a = 0, b = t
        log(f'|C(T)| = {st.Corder}, {len(st.Cgens)} generators')
        log(f'datum {a}: t = {t}, q = {c["q"]}, rank {st.n}, log2|D(Lambda_P)| = {root.log2D}, bound {bound}')
        os.makedirs(f'{HERE}/data_stage3', exist_ok=True)
        def dump(found, stats, complete, a=a, c=c):
            out = dict(datum=c, index=int(a), complete=complete, stats=dict(stats),
                       candidates=[dict(log2D=nd.log2D, ords=nd.ords, basis=str(nd.Xb)) for nd in found])
            json.dump(out, open(f'{HERE}/data_stage3/k0_{a}.json', 'w'))
        found, stats = search(st, bound, log, dump=dump)
