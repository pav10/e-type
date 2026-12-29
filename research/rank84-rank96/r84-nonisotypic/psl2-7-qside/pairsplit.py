"""Constructive proof check: every pair (M, γ, W), 2M ⊂ W ⊂ M, W/2M ⊂ rad(γ mod 2), over Z_2 splits orthogonally
into rank-1/rank-2 pieces of the types used in locsig.py  (PLAN_stage3 §5h, Lemma).

Algorithm = the proof: s = min scale; B = (γ/2^s) mod 2 on M/2M; T = W/2M.  Choose a nondegenerate K̄ (dim 1 or 2)
with T = (T∩K̄) ⊕ (T∩K̄^⊥) by the four cases of the lemma; lift K (0/1 vectors); K is 2^s-modular so M = K ⊥ K^⊥,
and π_K(W) ⊂ W, so W = (W∩K) ⊥ (W∩K^⊥).  Recurse.  Every step is verified with exact rational arithmetic
(here over Z localised at 2: denominators must be odd).
Usage: python3 pairsplit.py [trials]"""
import sys, random, itertools
from fractions import Fraction as Fr

def v2(x):
    x = Fr(x)
    if x == 0: return 99
    n, d = x.numerator, x.denominator; v = 0
    while n % 2 == 0: n //= 2; v += 1
    while d % 2 == 0: d //= 2; v -= 1
    return v

def mat_mul(A, B): return [[sum(A[i][k]*B[k][j] for k in range(len(B))) for j in range(len(B[0]))] for i in range(len(A))]
def T_(A): return [list(r) for r in zip(*A)]

def inv(A):
    n = len(A); M = [[Fr(x) for x in row] + [Fr(int(i == j)) for j in range(n)] for i, row in enumerate(A)]
    for c in range(n):
        p = next(r for r in range(c, n) if M[r][c] != 0); M[c], M[p] = M[p], M[c]
        pv = M[c][c]; M[c] = [x/pv for x in M[c]]
        for r in range(n):
            if r != c and M[r][c] != 0: f = M[r][c]; M[r] = [a - f*b for a, b in zip(M[r], M[c])]
    return [row[n:] for row in M]

def is_2unit_int(x): return Fr(x).denominator % 2 == 1      # in Z_(2)

def rank2(rows):
    rows = [r[:] for r in rows]; rk = 0; n = len(rows[0]) if rows else 0
    for c in range(n):
        p = next((i for i in range(rk, len(rows)) if rows[i][c] % 2), None)
        if p is None: continue
        rows[rk], rows[p] = rows[p], rows[rk]
        for i in range(len(rows)):
            if i != rk and rows[i][c] % 2: rows[i] = [(a + b) % 2 for a, b in zip(rows[i], rows[rk])]
        rk += 1
    return rk

def span_mod2(gens, n):
    """all vectors of the F_2-span (as tuples)"""
    basis = []
    for g in gens:
        g = tuple(int(x) % 2 for x in g)
        if rank2([list(b) for b in basis] + [list(g)]) > len(basis): basis.append(g)
    out = set()
    for m in range(2**len(basis)):
        v = [0]*n
        for j, b in enumerate(basis):
            if (m >> j) & 1: v = [(a + c) % 2 for a, c in zip(v, b)]
        out.add(tuple(v))
    return out, basis

def choose_K(B, Tspan, n):
    """lemma: returns list of 1 or 2 F_2 vectors spanning K̄ (B nondegenerate on it) with T split"""
    Bf = lambda x, y: sum(x[i]*B[i][j]*y[j] for i in range(n) for j in range(n)) % 2
    Tl = [t for t in Tspan if any(t)]
    for t in Tl:                                                  # case 1
        if Bf(t, t): return [t], 1
    for t, u in itertools.combinations(Tl, 2):                     # case 2
        if Bf(t, u): return [t, u], 2
    allv = [v for v in itertools.product((0, 1), repeat=n) if any(v)]
    for t in Tl:                                                  # case 3
        for v in allv:
            if Bf(t, v): return [t, list(v)], 3
    for v in allv:                                                # case 4
        if Bf(v, v): return [list(v)], 4
    for v, w in itertools.combinations(allv, 2):
        if Bf(v, w): return [list(v), list(w)], 4
    raise AssertionError('B = 0')

def split(G, Wb, depth=0, pieces=None, stats=None):
    """G: n x n Gram (Fractions, Z_(2)-integral) of current M in its basis; Wb: list of column vectors (M-coords)
    spanning W over Z_(2).  Appends pieces (gram, T-part as 0/1 vectors in piece coords)."""
    n = len(G)
    if n == 0: return
    s = min(v2(G[i][j]) for i in range(n) for j in range(n))
    B = [[int((Fr(G[i][j]) / 2**s) % 2) if True else 0 for j in range(n)] for i in range(n)]
    B = [[(Fr(G[i][j]) / 2**s).numerator * pow((Fr(G[i][j]) / 2**s).denominator, -1, 2) % 2 for j in range(n)] for i in range(n)]
    Tspan, _ = span_mod2([[int(Fr(w[i]).numerator * pow(Fr(w[i]).denominator, -1, 2)) % 2 for i in range(n)] for w in Wb], n)
    if s == 0:                                                     # T must lie in rad(B)
        for t in Tspan:
            assert all(sum(t[i]*B[i][j] for i in range(n)) % 2 == 0 for j in range(n)), 'T not in radical'
    Kv, case = choose_K(B, Tspan, n); stats[case] = stats.get(case, 0) + 1
    r = len(Kv)
    Kcols = [[Fr(x) for x in k] for k in Kv]                     # n x r as list of columns
    GK = [[sum(Kcols[a][i]*G[i][j]*Kcols[b][j] for i in range(n) for j in range(n)) for b in range(r)] for a in range(r)]
    # 2^s-modular: det(GK / 2^s) a 2-adic unit
    d = GK[0][0] if r == 1 else GK[0][0]*GK[1][1] - GK[0][1]**2
    assert v2(d) == r*s, 'K not 2^s-modular'
    GKi = inv(GK)
    def proj(x):  # π_K(x) in M-coords
        c = [sum(Kcols[a][i]*G[i][j]*x[j] for i in range(n) for j in range(n)) for a in range(r)]
        y = [sum(GKi[a][b]*c[b] for b in range(r)) for a in range(r)]
        assert all(is_2unit_int(t) for t in y), 'projection not integral'
        return [sum(y[a]*Kcols[a][i] for a in range(r)) for i in range(n)]
    # W splits: π_K(w) ∈ W for generators; test membership via W ⊃ 2M and mod-2 span
    for w in Wb:
        p = proj(w); pm = tuple(int(Fr(x).numerator * pow(Fr(x).denominator, -1, 2)) % 2 for x in p)
        assert pm in Tspan, 'π_K(W) not in W'
    # complement basis: images (I - π) e_i, pick n - r independent ones mod 2 (unimodular complement)
    comp = []
    for i in range(n):
        e = [Fr(int(i == j)) for j in range(n)]; q = [a - b for a, b in zip(e, proj(e))]
        cand = comp + [q]
        if rank2([[int(Fr(x).numerator * pow(Fr(x).denominator, -1, 2)) % 2 for x in c] for c in [*Kcols, *cand]]) == r + len(cand):
            comp.append(q)
    assert len(comp) == n - r, 'complement rank'
    # piece record: T-part in K-coords
    Tk = []
    for w in Wb:
        p = proj(w)
        coeff = [sum(GKi[a][b]*sum(Kcols[b][i]*G[i][j]*w[j] for i in range(n) for j in range(n)) for b in range(r)) for a in range(r)]
        Tk.append([int(Fr(c).numerator * pow(Fr(c).denominator, -1, 2)) % 2 for c in coeff])
    pieces.append((s, GK, sorted(span_mod2(Tk, r)[0])))
    # recurse on complement: Gram and W ∩ K^⊥ = (I - π)(W) in complement coords
    C = comp; m = len(C)
    GC = [[sum(C[a][i]*G[i][j]*C[b][j] for i in range(n) for j in range(n)) for b in range(m)] for a in range(m)]
    # coordinates of (I-π)w in basis C (plus K): solve [K | C] x = v
    BasisM = [[*([Kcols[a][i] for a in range(r)]), *([C[b][i] for b in range(m)])] for i in range(n)]
    Bi = inv(BasisM)
    assert all(is_2unit_int(x) for row in Bi for x in row), 'K ⊕ C not unimodular'
    WC = []
    for w in Wb:
        q = [a - b for a, b in zip(w, proj(w))]
        x = [sum(Bi[i][j]*q[j] for j in range(n)) for i in range(n)]
        assert all(xx == 0 for xx in x[:r])
        WC.append(x[r:])
    WC += [[Fr(2*int(i == j)) for j in range(m)] for i in range(m)]
    split(GC, WC, depth + 1, pieces, stats)

def classify(s, GK, Tk):
    r = len(GK)
    if r == 1: return 'rank1'
    a, b, c = GK[0][0]/2**s, GK[0][1]/2**s, GK[1][1]/2**s
    even = v2(a) >= 1 and v2(c) >= 1
    if even: return 'H/A'                                   # any T allowed
    nz = [t for t in Tk if any(t)]
    if len(nz) == 1:                                        # T a line: must be the isotropic vector of the odd plane
        t = nz[0]; q = (t[0]*t[0]*a + 2*t[0]*t[1]*b + t[1]*t[1]*c)
        return 'odd+isoline' if v2(q) >= 1 else 'BAD(odd plane, anisotropic line)'
    return 'odd plane T=%d' % len(nz)                      # only arises via cases 3/4 -> check

def random_pair(rng, n=6):
    while True:
        blocks = []; r = 0
        while r < n:
            a = rng.randint(0, 4); kind = rng.choice('uuuHA') if r + 2 <= n else 'u'
            if kind == 'u': blocks.append([[2**a*rng.choice((1, 3, 5, 7))]]); r += 1
            elif kind == 'H': blocks.append([[0, 2**a], [2**a, 0]]); r += 2
            else: blocks.append([[2**(a+1), 2**a], [2**a, 2**(a+1)]]); r += 2
        G = [[0]*n for _ in range(n)]; p = 0
        for bl in blocks:
            k = len(bl)
            for i in range(k):
                for j in range(k): G[p+i][p+j] = bl[i][j]
            p += k
        rad = [i for i in range(n) if all(G[i][j] % 2 == 0 for j in range(n))]
        T = []
        for _ in range(rng.randint(0, len(rad))):
            v = [0]*n
            for i in rad: v[i] = rng.randint(0, 1)
            T.append(v)
        # random unimodular change of basis (odd determinant) to hide the structure
        while True:
            U = [[rng.randint(-3, 3) for _ in range(n)] for _ in range(n)]
            Ui = None
            try: Ui = inv(U)
            except StopIteration: continue
            if all(is_2unit_int(x) for row in Ui for x in row): break
        Gn = mat_mul(mat_mul(T_(U), G), U)                      # new basis = columns of U
        Wgens = [[Fr(2*int(i == j)) for j in range(n)] for i in range(n)] + [[Fr(x) for x in t] for t in T]
        Wn = [[sum(Ui[i][j]*w[j] for j in range(n)) for i in range(n)] for w in Wgens]
        return [[Fr(x) for x in row] for row in Gn], Wn

def main():
    trials = int(sys.argv[1]) if len(sys.argv) > 1 else 300
    rng = random.Random(7); kinds = {}; stats = {}
    for t in range(trials):
        G, W = random_pair(rng)
        pieces = []
        split(G, W, pieces=pieces, stats=stats)
        for s, GK, Tk in pieces:
            k = classify(s, GK, Tk); kinds[k] = kinds.get(k, 0) + 1
            assert not k.startswith('BAD'), (G, W, pieces)
    print(f'{trials} random pairs split; lemma cases used {dict(sorted(stats.items()))}; piece kinds {kinds}')

if __name__ == '__main__':
    main()
