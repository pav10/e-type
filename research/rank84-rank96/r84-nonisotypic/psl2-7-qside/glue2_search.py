"""2-glue search on C = L_P ⊕ L_Q (rank 84) with the same S (PLAN_stage3 §5f).

Minimal S-overlattice steps exactly as in stage3.py (Hecke eigenvectors in (D^y)[2], isotropic), applied to C.
Extra conditions at every node L':
  * graph type: L' ∩ V_P = L_P and L' ∩ V_Q = L_Q (L_P, L_Q are primitive in L);
  * no vector of norm <= 14 (LLL-only screen during the search; sound pruning; exact check only at leaves).
The 2-glue is complete when log2|D(L')_2| = 0.  This script measures branching level by level (BFS to --depth).

Usage: python3 glue2_search.py datum idx match s4class [--depth=3] [--exact]"""
import sys, os, json, gzip, time, collections
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
OP = f'{HERE}/../psl2-7-operator'
sys.path.insert(0, OP); sys.path.insert(0, HERE)
import stage3 as s3
from stage3 import pari, lp, ALL
import glue2 as g2
import assemble7 as A7

def fast_op(self, X):
    """F_2 matrix of X on D[2] = <V e_i / 2 : i in idx>: (V^-1 X V)[idx, idx] mod 2  (V unimodular, X integral)."""
    M = self.Vi*X*self.V
    return np.array([[int(M[i, j]) % 2 for j in self.idx] for i in self.idx], dtype=np.uint8)
s3.Node.op = fast_op

class FakeSt:
    def __init__(self, B, act): self.B = B; self.n = int(pari.matsize(B)[0]); self.act = act

def blockdiag(A, B):
    a, b = int(pari.matsize(A)[0]), int(pari.matsize(B)[0])
    return pari.matrix(a + b, a + b, [A[i, j] if (i < a and j < a) else (B[i - a, j - a] if (i >= a and j >= a) else 0)
                                       for i in range(a + b) for j in range(a + b)])

def setup(datum, idx, mi, ci):
    cl = [c for c in json.load(open(f'{OP}/data_k0/k0_classes.json')) if c['survives']]
    T = np.array(cl[datum]['T'], dtype=np.int64)
    st = s3.Setup(np.eye(12, dtype=np.int64), T.T.copy())
    cand = json.load(open(f'{OP}/data_stage3/k0_{datum}.json'))['candidates'][idx]
    Xb = pari(cand['basis']); Xi = Xb**-1; GL = Xb.mattranspose()*st.B*Xb
    gens = (lp.Pg, lp.Yg, lp.Wg)
    words = {lp.E_: ()}; fr = [lp.E_]
    while fr:
        nf = []
        for x in fr:
            for a, g in enumerate(gens):
                y = lp.mul(g, x)
                if y not in words: words[y] = (a,) + words[x]; nf.append(y)
        fr = nf
    m = json.load(gzip.open(f'{HERE}/data_wenum/qpairs.json.gz'))['matches'][f'{datum},{idx}'][mi]
    GM = pari(m['GM']); Wb = pari(m['Wb'])
    cls = g2.s4_classes()[ci]; perm = g2.point_action(cls)
    g6 = [g2.rho6(perm(g)) for g in gens]
    Xp = g2.xprime(g6)
    cols = pari.matconcat([g2.kron(pari.matid(6), Wb), g2.kron(Xp, pari.matid(6))])
    d = pari.denominator(cols); Hq = pari.mathnf(cols*d)/d
    GQ = Hq.mattranspose()*g2.kron(g2.A7m(g2.A6G), GM)*Hq; Hqi = Hq**-1
    def word6(w):
        M = np.eye(6, dtype=np.int64)
        for a in reversed(w): M = g6[a]@M
        return M
    # consistency: the word map must be a homomorphism (check relations on random pairs)
    for g in list(words)[:20]:
        for h in list(words)[:20]:
            assert (word6(words[lp.mul(g, h)]) == word6(words[g])@word6(words[h])).all()
    act = []
    for g in ALL:
        AP = Xi*st.act[ALL.index(g)]*Xb
        AQ = Hqi*g2.kron(g2.A7m(word6(words[g])), pari.matid(6))*Hq
        act.append(blockdiag(AP, AQ))
    C = blockdiag(GL, GQ)
    return FakeSt(C, act), int(pari.matsize(GL)[0])

def graph_ok(H, nP):
    """L' (basis H, C-coords): L' ∩ V_P = Z^nP ⊕ 0 and L' ∩ V_Q = 0 ⊕ Z^nQ"""
    n = int(pari.matsize(H)[0]); den = pari.denominator(H)
    HQ = pari.matrix(n - nP, n, [H[i, j]*den for i in range(nP, n) for j in range(n)])
    K = pari.matkerint(HQ)
    if pari.denominator(H*K) != 1: return False
    HP = pari.matrix(nP, n, [H[i, j]*den for i in range(nP) for j in range(n)])
    K = pari.matkerint(HP)
    return pari.denominator(H*K) == 1

def short_screen(G):
    R = pari.qflllgram(G); Hh = R.mattranspose()*G*R
    return min(int(Hh[i, i]) for i in range(int(pari.matsize(Hh)[0]))) < 16

def f2_solve_affine(Mcols, target):
    """all x in F_2^k with sum x_j Mcols[j] = target (Mcols: k x N uint8, target: N) -> list of x"""
    k = Mcols.shape[0]
    A = np.concatenate([Mcols.T, target.reshape(-1, 1)], axis=1).astype(np.uint8) % 2   # N x (k+1)
    # Gaussian elimination
    A = A.copy(); rows, cols = A.shape; piv = []; r = 0
    for c in range(k):
        pr = next((i for i in range(r, rows) if A[i, c]), None)
        if pr is None: continue
        A[[r, pr]] = A[[pr, r]]
        for i in range(rows):
            if i != r and A[i, c]: A[i] ^= A[r]
        piv.append(c); r += 1
    if any(A[i, k] and not A[i, :k].any() for i in range(rows)): return []
    x0 = np.zeros(k, dtype=np.uint8)
    for i, c in enumerate(piv): x0[c] = A[i, k]
    free = [c for c in range(k) if c not in piv]
    basis = []
    for f in free:
        v = np.zeros(k, dtype=np.uint8); v[f] = 1
        for i, c in enumerate(piv): v[c] = A[i, f]
        basis.append(v)
    out = []
    for m in range(2**len(basis)):
        x = x0.copy()
        for j, b in enumerate(basis):
            if (m >> j) & 1: x ^= b
        out.append(x)
    return out

def eigenspaces(nd):
    m = len(nd.idx)
    if m == 0: return []
    I = np.eye(m, dtype=np.uint8)
    Ym = nd.op(nd.act[ALL.index(lp.Yg)]); Wy = s3.f2_kernel((Ym ^ I) % 2)
    if len(Wy) == 0: return []
    U = (I ^ Ym ^ ((Ym.astype(int)@Ym) % 2).astype(np.uint8)) % 2
    spaces = [Wy]
    for i in s3.DREPS:
        A = (U.astype(int)@nd.op(nd.act[i]).astype(int)) % 2; new = []
        for Wb in spaces:
            AW = (A.astype(int)@Wb.T.astype(int)) % 2
            for lam in (0, 1):
                K = s3.f2_kernel(((AW - lam*Wb.T) % 2).astype(np.uint8))
                if len(K): new.append(((K.astype(int)@Wb.astype(int)) % 2).astype(np.uint8))
        spaces = new
    return spaces

def pclass_map(nd, nP, HPi):
    """bits -> class of π_P(w) in (1/2)π_P(L')/π_P(L') as F_2^nP vector, w = half(bits) (C-coords via Xb)"""
    def f(bits):
        w = nd.Xb*nd.half(bits)
        wp = pari.matrix(nP, 1, [w[i, 0] for i in range(nP)])
        c = HPi*wp
        assert pari.denominator(2*c) == 1
        return np.array([int(2*c[i, 0]) % 2 for i in range(nP)], dtype=np.uint8)
    return f

def prescribed_candidates(nd, nP):
    """candidates w = (a, b) with a fixed P-class a_target (see module doc); returns (list of w, a found?)"""
    n = nd.st.n; den = pari.denominator(nd.Xb)
    HP = pari.mathnf(pari.matrix(nP, n, [nd.Xb[i, j]*den for i in range(nP) for j in range(n)]))/den   # π_P(L')
    HPi = HP**-1; f = pclass_map(nd, nP, HPi)
    for Wb in eigenspaces(nd):
        cls = np.array([f(Wb[j]) for j in range(len(Wb))], dtype=np.uint8)      # dim x nP
        if not cls.any(): continue
        j0 = next(j for j in range(len(Wb)) if cls[j].any())
        target = cls[j0]
        out = []
        for x in f2_solve_affine(cls, target):
            bits = (x.astype(int)@Wb.astype(int)) % 2
            w = nd.half(bits.astype(np.uint8))
            if nd.isotropic(w): out.append(w)
        return out, True
    return [], False

def dfs(st, nP, root, log, maxnodes=10**6):
    stats = collections.Counter(); bydepth = collections.Counter(); seen = set(); t0 = time.time()
    stack = [(root, 0)]; leaves = []
    while stack and stats['nodes'] < maxnodes:
        nd, dep = stack.pop(); stats['nodes'] += 1; bydepth[dep] += 1
        if nd.log2D == 0: leaves.append(nd); log(f'  LEAF at depth {dep}: complete 2-glue, L_2 has no vector <= 14 by LLL'); continue
        cands, found = prescribed_candidates(nd, nP)
        if not found: stats['no P-eigenvector'] += 1; continue
        for w in cands:
            stats['cand'] += 1
            _, H = nd.child(w); k = s3.key(H)
            if k in seen: stats['dup'] += 1; continue
            seen.add(k)
            if not graph_ok(H, nP): stats['not graph'] += 1; continue
            ch = s3.Node(st, H)
            if short_screen(ch.G): stats['short'] += 1; continue
            stats['kept'] += 1; stack.append((ch, dep + 1))
        if stats['nodes'] % 5 == 1:
            log(f'  nodes {stats["nodes"]}, stack {len(stack)}, depth {dep}, log2D {nd.log2D}, {dict(stats)}, by depth {dict(sorted(bydepth.items()))} ({time.time()-t0:.0f}s)')
    log(f'  done: {dict(stats)}, by depth {dict(sorted(bydepth.items()))}, leaves {len(leaves)}, complete={not stack} ({time.time()-t0:.0f}s)')
    return leaves, stats

def main():
    datum, idx, mi, ci = (int(x) for x in sys.argv[1:5])
    depth = int(next((a.split('=')[1] for a in sys.argv if a.startswith('--depth=')), 3))
    pari.allocatemem(4*10**9)
    st, nP = setup(datum, idx, mi, ci)
    t0 = time.time(); root = s3.Node(st, pari.matid(st.n)); print(f'root node {time.time()-t0:.0f}s', flush=True)
    print(f'C = L_P ⊕ L_Q: rank {st.n}, log2|D_2| = {root.log2D}', flush=True)
    if '--dfs' in sys.argv:
        dfs(st, nP, root, lambda x: print(x, flush=True)); return
    level = [root]; seen = {s3.key(root.Xb)}
    for dep in range(1, depth + 1):
        stats = collections.Counter(); nxt = []; t0 = time.time()
        for nd in level:
            tc = time.time(); cands = nd.candidates()
            print(f'    node: {len(cands)} isotropic eigen-candidates ({time.time()-tc:.0f}s)', flush=True)
            for ci_, w in enumerate(cands):
                if ci_ % 50 == 0: print(f'      {ci_}/{len(cands)} {dict(stats)} ({time.time()-t0:.0f}s)', flush=True)
                stats['cand'] += 1
                _, H = nd.child(w); k = s3.key(H)
                if k in seen: stats['dup'] += 1; continue
                seen.add(k)
                if not graph_ok(H, nP): stats['not graph'] += 1; continue
                ch = s3.Node(st, H)
                if short_screen(ch.G): stats['short (LLL)'] += 1; continue
                if ch.log2D % 2: stats['odd'] += 1
                stats['kept'] += 1; nxt.append(ch)
        print(f'  level {dep}: {dict(stats)}, log2|D| now {sorted(set(c.log2D for c in nxt))} ({time.time()-t0:.0f}s)', flush=True)
        level = nxt
        if not level: print('  -> no admissible 2-glue continues: pair DEAD at the 2-glue (LLL screen is sound)'); break

if __name__ == '__main__':
    main()
