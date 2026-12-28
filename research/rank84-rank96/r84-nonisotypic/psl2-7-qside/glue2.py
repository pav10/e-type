"""2-glue for a matched (L_P, W, M)  (PLAN_stage3 §5f).

* The Q side is rebuilt inside the same S = PSL2(7) as lambda_p (permutations of P^1(F_7)): S acts on the 7
  conjugates of an S4 subgroup H; the two conjugacy classes of S4 give the two identifications (outer automorphism).
  A6 = sum-zero lattice of Z^7, X' = the S-sublattice of index 8 with 2A6 ⊂ X', L_Q = A6⊗W + X'⊗M, S acting on A6.
* D = (L^#/L)_2 is written as ⊕ Z/d_i (SNF); S-homs D_P -> D_Q are the integer matrices X with d_i X_ji ≡ 0 (e_j)
  and X A_P(g) ≡ A_Q(g) X (row j mod e_j) for the generators g; solved exactly with matsolvemod.
* An admissible 2-glue is an S-equivariant anti-isometry X (bijective, b_Q(Xa,Xb) = -b_P(a,b), q_Q(Xa) = -q_P(a)).
  Its graph gives L_2 = L_P ⊕ L_Q + graph(X) ⊂ L, which must have min >= 16.

Usage: python3 glue2.py datum idx match [--enum]"""
import sys, os, json, gzip, itertools, collections, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
OP = f'{HERE}/../psl2-7-operator'
sys.path.insert(0, OP); sys.path.insert(0, HERE)
import stage3 as s3
from stage3 import pari, lp, ALL
import assemble7 as A7

# ---------- S4 subgroups and the 7-point actions ----------
def gen_group(gens):
    G = {lp.E_}; fr = [lp.E_]
    while fr:
        nf = []
        for x in fr:
            for g in gens:
                y = lp.mul(g, x)
                if y not in G: G.add(y); nf.append(y)
        fr = nf
    return frozenset(G)
def order(g):
    k, x = 1, g
    while x != lp.E_: x = lp.mul(g, x); k += 1
    return k
def s4_classes():
    Sl = sorted(lp.S); o4 = [g for g in Sl if order(g) == 4]; o3 = [g for g in Sl if order(g) == 3]
    found = []
    for a in o4:
        for b in o3:
            H = gen_group([a, b])
            if len(H) == 24 and H not in found: found.append(H)
    # split into conjugacy classes
    classes = []
    for H in found:
        if any(H in c for c in classes): continue
        conj = {frozenset(lp.mul(g, lp.mul(h, lp.inv(g))) for h in H) for g in Sl}
        classes.append(sorted(conj, key=lambda X: sorted(X)))
    assert len(classes) == 2 and all(len(c) == 7 for c in classes)
    return classes
def point_action(cls):
    """g -> 7x7 permutation matrix (column convention) for conjugation on the 7 subgroups of cls"""
    idx = {H: i for i, H in enumerate(cls)}
    def perm(g):
        P = np.zeros((7, 7), dtype=np.int64)
        for i, H in enumerate(cls):
            Hg = frozenset(lp.mul(g, lp.mul(h, lp.inv(g))) for h in H); P[idx[Hg], i] = 1
        return P
    return perm

Bas = np.array([[1 if j == i else (-1 if j == 6 else 0) for j in range(7)] for i in range(6)]).T   # A6 basis (7x6)
A6G = Bas.T@Bas
def rho6(P7):
    X = np.linalg.lstsq(Bas.astype(float), (P7@Bas).astype(float), rcond=None)[0]
    Xi = np.round(X).astype(np.int64); assert (Bas@Xi == P7@Bas).all(); return Xi
def xprime(gens6):
    """X' (columns, A6 coords): 2A6 + lift of the unique 3-dim S-invariant subspace of A6/2A6"""
    for v in itertools.product((0, 1), repeat=6):
        if not any(v): continue
        span = {tuple(v)}; fr = [np.array(v)]
        while fr:
            nf = []
            for x in fr:
                for g in gens6:
                    y = tuple((g@x) % 2)
                    if y not in span:
                        # add y and all sums
                        new = {tuple((np.array(y) + np.array(z)) % 2) for z in span} | {y}
                        for z in new:
                            if z not in span: span.add(z); nf.append(np.array(z))
            fr = nf
        span.add((0,)*6)
        if len(span) == 8:
            C = pari.matrix(6, len(span), [x[i] for i in range(6) for x in sorted(span)])
            return pari.mathnf(pari.matconcat([C, 2*pari.matid(6)]))
    raise RuntimeError

# ---------- finite quadratic modules ----------
class Disc:
    """2-part of L^#/L with S-action.  G: Gram (pari), acts: list of integer matrices (pari) on L-coords."""
    def __init__(self, G, acts):
        n = int(pari.matsize(G)[0]); self.n = n
        Hb = A7.p_dual(G, 2); self.Hb = Hb
        K = Hb**-1                                            # L in Hb-coords (integral)
        S = pari.matsnf(K, 1); U, V, Dm = S[0], S[1], S[2]
        ds = [int(abs(Dm[i, i])) for i in range(n)]
        keep = [i for i in range(n) if ds[i] > 1]
        self.U = U; self.Ui = U**-1; self.d = [ds[i] for i in keep]; self.keep = keep; self.r = len(keep)
        GH = Hb.mattranspose()*G*Hb
        Uik = pari.matconcat([self.Ui[:, i] if False else pari.matrix(n, 1, [self.Ui[a, i] for a in range(n)]) for i in keep])
        self.Gen = Hb*Uik                                     # generators of D in L-coords (columns)
        self.B = Uik.mattranspose()*GH*Uik                     # b(g_i, g_j) (rational)
        self.A = []
        for g in acts:                                        # action on SNF coords
            gH = Hb**-1*g*Hb; M = U*gH*self.Ui
            self.A.append(np.array([[int(M[keep[a], keep[b]] % self.d[a]) for b in range(self.r)] for a in range(self.r)], dtype=np.int64))
    def ords(self): return collections.Counter(int(np.log2(x)) for x in self.d)
    def reduce(self, c): return np.array([int(c[i]) % self.d[i] for i in range(self.r)], dtype=np.int64)

class Sub:
    """subgroup of a Disc generated by columns of an integer matrix C (r x m), with own SNF coordinates"""
    def __init__(self, D, C):
        r = D.r; self.D = D
        Lam = pari.mathnf(pari.matconcat([pari.matrix(r, C.shape[1], [int(x) for x in C.flatten()]),
                                          pari.matdiagonal(pari.vector(r, D.d))]))
        self.Bs = Lam; Bi = Lam**-1
        S = pari.matsnf(Bi*pari.matdiagonal(pari.vector(r, D.d)), 1); U, V, Dm = S[0], S[1], S[2]
        ds = [int(abs(Dm[i, i])) for i in range(r)]; keep = [i for i in range(r) if ds[i] > 1]
        self.d = [ds[i] for i in keep]; self.keep = keep; self.k = len(keep)
        self.Uc = U*Bi                                                    # coords: c = Uc x mod d'
        Ui = U**-1
        gl = []
        for i in keep:
            v = Lam*pari.matrix(r, 1, [Ui[a, i] for a in range(r)])
            gl.append([int(v[a, 0]) % D.d[a] for a in range(r)])
        self.gens = np.array(gl, dtype=np.int64).T                       # r x k
    def coords(self, x):
        c = self.Uc*pari.matrix(self.D.r, 1, [int(v) for v in x])
        assert pari.denominator(c) == 1
        return np.array([int(c[i, 0]) % self.d[j] for j, i in enumerate(self.keep)], dtype=np.int64)
    def op(self, A):
        """matrix (k x k) of the endomorphism A of D restricted to this subgroup (A must preserve it)"""
        cols = [self.coords(self.D.reduce(A@self.gens[:, j])) for j in range(self.k)]
        return np.array(cols, dtype=np.int64).T

def v2(x):
    x = int(x) % 8
    if x == 0: return 3
    c = 0
    while x % 2 == 0: x //= 2; c += 1
    return c

def kernel_mod8(M):
    """solution group of M x ≡ 0 (mod 8), x in (Z/8)^n.  Smith reduction over Z/8 with column transforms.
    Returns list of generators (numpy vectors mod 8)."""
    M = (np.array(M, dtype=np.int64) % 8).copy(); m, n = M.shape
    Q = np.eye(n, dtype=np.int64); piv = []      # piv: (col, valuation)
    r = 0; cols = list(range(n))
    for step in range(min(m, n)):
        sub = M[r:, step:]
        if not sub.any(): break
        vals = np.vectorize(v2)(sub); i, j = np.unravel_index(np.argmin(vals), vals.shape); i += r; j += step
        v = int(vals.min())
        M[[r, i]] = M[[i, r]]
        M[:, [step, j]] = M[:, [j, step]]; Q[:, [step, j]] = Q[:, [j, step]]
        unit = (int(M[r, step]) >> v) % 8; uinv = pow(unit, -1, 8)
        M[:, step] = (M[:, step]*uinv) % 8; Q[:, step] = (Q[:, step]*uinv) % 8
        pv = 1 << v
        # clear row r (column ops) and column step (row ops)
        for c in range(step + 1, n):
            if M[r, c] % 8:
                f = (int(M[r, c]) // pv) % 8
                M[:, c] = (M[:, c] - f*M[:, step]) % 8; Q[:, c] = (Q[:, c] - f*Q[:, step]) % 8
        for rr in range(m):
            if rr != r and M[rr, step] % 8:
                f = (int(M[rr, step]) // pv) % 8
                M[rr] = (M[rr] - f*M[r]) % 8
        piv.append(v); r += 1
    gens = []
    for c in range(n):
        if c < len(piv): k = 3 - piv[c]           # need 2^v y ≡ 0 mod 8 -> y ∈ 2^{3-v} Z
        else: k = 0
        if k < 3: gens.append((Q[:, c]*(1 << k)) % 8)
    return gens

def hom_S(DP, DQ):
    """Hom(DP, DQ) commuting with the ops .A ; returns (generators as rQ x rP matrices mod 8, size of Hom)"""
    rP, rQ = len(DP.d), len(DQ.d); nv = rP*rQ
    var = lambda j, i: j*rP + i
    rows = []
    for j in range(rQ):
        sc = 8 // DQ.d[j]
        for i in range(rP):
            row = [0]*nv; row[var(j, i)] = DP.d[i]*sc; rows.append(row)
        for AP, AQ in zip(DP.A, DQ.A):
            for i in range(rP):
                row = [0]*nv
                for k in range(rP): row[var(j, k)] += int(AP[k, i])*sc
                for k in range(rQ): row[var(k, i)] -= int(AQ[j, k])*sc
                rows.append(row)
    gens = kernel_mod8(rows)
    # Hom = <gens> / N, N = entries ≡ 0 mod e_j; count via HNF over Z
    mods = [DQ.d[j] for j in range(rQ) for i in range(rP)]
    Gm = pari.matrix(nv, len(gens) + nv, [int(g[t]) for t in range(nv) for g in gens] + [0]*0) if False else None
    cols = [list(map(int, g)) for g in gens] + [[mods[t] if t == u else 0 for t in range(nv)] for u in range(nv)]
    H = pari.mathnf(pari.matrix(nv, len(cols), [cols[c][t] for t in range(nv) for c in range(len(cols))]))
    size = 1
    for t in range(nv): size *= mods[t]
    size //= abs(int(pari.matdet(H)))
    Xs = [np.array(g, dtype=np.int64).reshape(rQ, rP) for g in gens]
    return Xs, size

def main():
    datum, idx, mi = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
    pari.allocatemem(4*10**9)
    cl = [c for c in json.load(open(f'{OP}/data_k0/k0_classes.json')) if c['survives']]
    T = np.array(cl[datum]['T'], dtype=np.int64)
    st = s3.Setup(np.eye(12, dtype=np.int64), T.T.copy())
    cand = json.load(open(f'{OP}/data_stage3/k0_{datum}.json'))['candidates'][idx]
    Xb = pari(cand['basis']); Xi = Xb**-1; GL = Xb.mattranspose()*st.B*Xb
    gens = (lp.Pg, lp.Yg, lp.Wg)
    # all of S on L_P coords, as words in the generators (for transporting to the Q side consistently)
    words = {lp.E_: ()}; fr = [lp.E_]
    while fr:
        nf = []
        for x in fr:
            for a, g in enumerate(gens):
                y = lp.mul(g, x)
                if y not in words: words[y] = (a,) + words[x]; nf.append(y)
        fr = nf
    DRE = [ALL[i] for i in s3.DREPS]
    actP = [Xi*st.act[ALL.index(g)]*Xb for g in [lp.Yg] + DRE]
    DP = Disc(GL, actP)
    print(f'D_P: ords {dict(sorted(DP.ords().items()))}', flush=True)
    m = json.load(gzip.open(f'{HERE}/data_wenum/qpairs.json.gz'))['matches'][f'{datum},{idx}'][mi]
    GM = pari(m['GM']); Wb = pari(m['Wb'])
    for ci, cls in enumerate(s4_classes()):
        perm = point_action(cls)
        g6 = [rho6(perm(g)) for g in gens]
        Xp = xprime(g6)
        cols = pari.matconcat([A7.__dict__.get('kron', None)(pari.matid(6), Wb) if False else kron(pari.matid(6), Wb), kron(Xp, pari.matid(6))])
        d = pari.denominator(cols); Hq = pari.mathnf(cols*d)/d                   # L_Q basis in A6⊗M coords
        GQ = Hq.mattranspose()*kron(A7m(A6G), GM)*Hq
        def word6(w):
            M = np.eye(6, dtype=np.int64)
            for a in reversed(w): M = g6[a]@M
            return M
        # check the word map is a homomorphism on generators (sanity)
        actQ = [Hq**-1*kron(A7m(word6(words[g])), pari.matid(6))*Hq for g in [lp.Yg] + DRE]
        for a in actQ: assert pari.denominator(a) == 1
        DQ = Disc(GQ, actQ)
        t0 = time.time()
        subs = []
        for D in (DP, DQ):
            uy = (np.eye(D.r, dtype=np.int64) + D.A[0] + D.A[0]@D.A[0])*3      # 3 = 1/3 mod 8 (x 3 = 9 = 1)
            uy = np.array([[int(uy[a, b]) % D.d[a] for b in range(D.r)] for a in range(D.r)])
            Sy = Sub(D, uy)
            Sy.A = [Sy.op(np.array([[int(x) % D.d[a] for x in row] for a, row in enumerate(uy@As)])) for As in D.A[1:]]
            subs.append(Sy)
        print("   D^y sizes", subs[0].d, subs[1].d, "ops", len(subs[0].A), flush=True)
        res = hom_S(subs[0], subs[1])
        print(f'   D^y: P {subs[0].d}, Q {subs[1].d}', flush=True)
        print(f' S4 class {ci}: D_Q ords {dict(sorted(DQ.ords().items()))}; |Hom_S(D_P, D_Q)| = '
              f'{res[1]} = 2^{int(round(np.log2(res[1])))} ({time.time()-t0:.0f}s)', flush=True)

A7m = lambda a: pari.matrix(a.shape[0], a.shape[1], [int(x) for x in a.flatten()])
def kron(A, B):
    ra, ca = int(pari.matsize(A)[0]), int(pari.matsize(A)[1]); rb, cb = int(pari.matsize(B)[0]), int(pari.matsize(B)[1])
    return pari.matrix(ra*rb, ca*cb, [A[i//rb, j//cb]*B[i % rb, j % cb] for i in range(ra*rb) for j in range(ca*cb)])

if __name__ == '__main__':
    main()
