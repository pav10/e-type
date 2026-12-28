"""Stage 3, Morita form (PLAN_stage3.md §2).  k = 0 data (y = 1).

eps = N_P/7 and h = u(1-eps), u = (1+y+y^2)/3, are orthogonal idempotents of Z_2 S, and eps + h generates the principal
2-block (Z_2 S eps contains P(1); Z_2 S h contains P(3), P(3bar)).  Hence (Morita) an S-stable overlattice L_P of
Lambda_P of 2-power index with eps L_P = F is determined by H' = L_P ∩ hV, and L_P = Lambda_P + Z S H'.
H' is a lattice of rank 2d in hV containing H0 = Lambda_P ∩ hV, with [H':H0] a power of 2, stable 2-adically under
the Hecke operators h s (s in S), which act on hV through Q(sqrt-7) (2 = p pbar splits).  A minimal step is
H' -> H' + Z w with w in H'/2, w mod H' a joint Hecke eigenvector, subject to
  (i) (w,w) even, (ii) (w, s w) in Z for all s, (iii) (w, Lambda_P) and (w, s H') in Z, (iv) eps s w in F (2-adically),
and each step multiplies [L_P : Lambda_P] by 2^3.  Pruning: min(H') >= 16 (rank 2d) and, at reported nodes, the full
check min(L_P) >= 16.  Dedup by HNF of H' up to the centraliser C(T).

Usage: python3 stage3b.py [--maxnodes=N] <k0 survivor indices>"""
import sys, os, json, time, collections
import numpy as np
import stage3 as s3
from stage3 import pari, M_, lp, ALL, DREPS, HERE

def kerint(A):
    """integer basis (columns) of {x in Z^n : A x = 0} for rational A"""
    den = pari.denominator(A); return pari.matkerint(A*den)

class Morita:
    def __init__(self, st):
        self.st = st; n = st.n; I = pari.matid(n)
        Pel = [lp.E_]
        for _ in range(6): Pel.append(lp.mul(lp.Pg, Pel[-1]))
        eps = sum((st.act[ALL.index(p)] for p in Pel[1:]), st.act[ALL.index(Pel[0])]) / 7
        Y = st.act[ALL.index(lp.Yg)]; u = (I + Y + Y*Y)/3
        assert eps*eps == eps and u*u == u and u*eps == eps*u
        self.eps = eps; self.h = u*(I - eps)
        self.Fb = kerint(eps - I)                       # F = Lambda_P ∩ V^P (columns)
        self.Fpinv = (self.Fb.mattranspose()*st.B*self.Fb)**-1*self.Fb.mattranspose()*st.B
        self.H0 = kerint(self.h - I)                    # H0 = Lambda_P ∩ hV
        self.r = int(pari.matsize(self.H0)[1])
        self.hA = [self.h*st.act[i] for i in DREPS]     # Hecke operators on hV
        self.Bi = st.B**-1
    def coords(self, Hb, X):
        """coordinates of the columns of X (in span Hb) w.r.t. Hb"""
        G = Hb.mattranspose()*self.st.B*Hb
        return G**-1*(Hb.mattranspose()*self.st.B*X)

def mod2(C):
    """rational matrix with odd denominators -> F_2 numpy matrix"""
    r, c = int(pari.matsize(C)[0]), int(pari.matsize(C)[1]); out = np.zeros((r, c), dtype=np.uint8)
    for i in range(r):
        for j in range(c):
            x = C[i, j]; d = int(pari.denominator(x)); assert d % 2 == 1, 'even denominator'
            out[i, j] = int(pari.numerator(x)) % 2
    return out

def in_F2(mo, z):
    """z (column, Lambda coords) in F ⊗ Z_(2)?  (z must lie in V^P)"""
    c = mo.Fpinv*z
    if mo.Fb*c != z: return False
    return all(int(pari.denominator(c[i, 0])) % 2 == 1 for i in range(int(pari.matsize(c)[0])))

class HNode:
    def __init__(self, mo, Hb, steps):
        self.mo = mo; self.Hb = Hb; self.steps = steps
        self.G = Hb.mattranspose()*mo.st.B*Hb
    def candidates(self):
        mo = self.mo; r = mo.r; Hb = self.Hb
        ops = [mod2(mo.coords(Hb, A*Hb)) for A in mo.hA]
        spaces = [np.eye(r, dtype=np.uint8)]
        for A in ops:
            new = []
            for Wb in spaces:
                AW = (A.astype(int)@Wb.T.astype(int)) % 2
                for lam in (0, 1):
                    K = s3.f2_kernel(((AW - lam*Wb.T) % 2).astype(np.uint8))
                    if len(K): new.append(((K.astype(int)@Wb.astype(int)) % 2).astype(np.uint8))
            spaces = new
        out = []
        for Wb in spaces:
            for c in range(1, 2**len(Wb)):
                bits = np.zeros(r, dtype=np.uint8)
                for j in range(len(Wb)):
                    if (c >> j) & 1: bits ^= Wb[j]
                w = Hb*pari.matrix(r, 1, [int(b) for b in bits])/2
                if self.admissible(w): out.append(w)
        return out
    def admissible(self, w):
        st = self.mo.st; B = st.B
        if pari.Mod((w.mattranspose()*B*w)[0, 0], 2) != 0: return False
        if pari.denominator(B*w) != 1: return False                       # (w, Lambda_P) in Z
        for X in st.act:
            sw = X*w
            if pari.denominator((w.mattranspose()*B*sw)[0, 0]) != 1: return False
            if pari.denominator(sw.mattranspose()*B*self.Hb) != 1: return False   # (s w, H') in Z
            if not in_F2(self.mo, self.mo.eps*sw): return False
        return True
    def child(self, w):
        M = pari.matconcat([self.Hb, w]); den = pari.denominator(M)
        H = pari.mathnf(M*den)/den
        return HNode(self.mo, H, self.steps + 1)

def min_le14(G):
    R = pari.qflllgram(G); H = R.mattranspose()*G*R
    if min(int(H[i, i]) for i in range(int(pari.matsize(H)[0]))) < 16: return True
    return int(pari.qfminim(H, 14, 0)[0]) > 0

def hkey(Hb):
    den = pari.denominator(Hb); return (int(den), str(pari.mathnf(Hb*den)))
def orbit_keys(st, Hb):
    out = {hkey(Hb)}; fr = [Hb]
    while fr:
        nf = []
        for X in fr:
            for g in st.Cgens:
                Z = g*X; k = hkey(Z)
                if k not in out: out.add(k); nf.append(Z)
        fr = nf
    return out

def full_LP(mo, Hb):
    st = mo.st
    M = pari.matconcat([pari.matid(st.n)] + [X*Hb for X in st.act]); den = pari.denominator(M)
    Xb = pari.mathnf(M*den)/den
    return s3.Node(st, Xb)

def search(st, bound, log, maxnodes=10**7, dump=None):
    mo = Morita(st); log(f'  rank hV = {mo.r}, det H0 = {pari.factor(pari.matdet(mo.H0.mattranspose()*st.B*mo.H0))}')
    root = HNode(mo, mo.H0, 0); base = s3.Node(st, pari.matid(st.n)).log2D
    seen = orbit_keys(st, root.Hb); stack = [root]; found = []; stats = collections.Counter(); t0 = time.time()
    while stack and stats['nodes'] < maxnodes:
        nd = stack.pop(); stats['nodes'] += 1
        pred = base - 6*nd.steps
        if pred <= bound:
            LP = full_LP(mo, nd.Hb)
            assert LP.log2D == pred, (LP.log2D, pred)
            if min_le14(LP.G): stats['LP_short'] += 1; continue          # overlattices of it are short too
            found.append((nd, LP)); stats['found'] += 1
        for w in nd.candidates():
            stats['cands'] += 1
            ch = nd.child(w); k = hkey(ch.Hb)
            if k in seen: stats['dup'] += 1; continue
            seen |= orbit_keys(st, ch.Hb)
            if min_le14(ch.G): stats['short'] += 1; continue
            stats['kept'] += 1; stack.append(ch)
        if stats['nodes'] % 100 == 1:
            log(f'  nodes {stats["nodes"]}, stack {len(stack)}, steps {nd.steps}, {dict(stats)} ({time.time()-t0:.0f}s)')
            if dump: dump(found, stats, False)
    log(f'  done: {dict(stats)}, complete={not stack} ({time.time()-t0:.0f}s)')
    if dump: dump(found, stats, not stack)
    return found, stats

if __name__ == '__main__':
    log = lambda s: print(s, flush=True)
    opts = dict(a[2:].split('=') for a in sys.argv[1:] if a.startswith('--'))
    cl = [c for c in json.load(open(f'{HERE}/data_k0/k0_classes.json')) if c['survives']]
    os.makedirs(f'{HERE}/data_stage3', exist_ok=True)
    for a in [x for x in sys.argv[1:] if not x.startswith('--')]:
        c = cl[int(a)]; T = np.array(c['T'], dtype=np.int64); t = c['t']
        st = s3.Setup(np.eye(12, dtype=np.int64), T.T.copy()); bound = 12*t
        log(f'datum {a}: t = {t}, q = {c["q"]}, rank {st.n}, |C(T)| = {st.Corder}, bound {bound}')
        def dump(found, stats, complete, a=a, c=c):
            json.dump(dict(datum=c, index=int(a), complete=complete, stats=dict(stats),
                           candidates=[dict(steps=nd.steps, log2D=LP.log2D, H=str(nd.Hb), LP=str(LP.Xb)) for nd, LP in found]),
                      open(f'{HERE}/data_stage3/k0b_{a}.json', 'w'))
        search(st, bound, log, int(opts.get('maxnodes', 10**7)), dump)
