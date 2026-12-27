"""Classes of genus(K) (K = Coxeter-Todd) by 2-neighbour closure: for each class X, Aut(X)-orbits on singular points
of X/2X (x^2 = 0 mod 4), one 2-neighbour per orbit, iso test by qfisom.  The 2-neighbour graph of the genus is
connected (2 does not divide det, rank >= 3), so closure under all line-neighbours gives the whole genus.
Writes data_k0/genus.json (Gram matrices, |Aut|, root counts) and checks the mass sum."""
import json, itertools, numpy as np
from fractions import Fraction
import cypari2
pari = cypari2.Pari(); pari.allocatemem(2*10**9)
M_ = lambda a: pari.matrix(len(a), len(a[0]), [int(x) for r in a for x in r])
L_ = lambda m: [[int(m[i, j]) for j in range(m.ncols())] for i in range(m.nrows())]
B0 = np.array(json.load(open('gram.json')), dtype=np.int64)
def hnf_rows(g): return np.array(L_(pari.mathnf(M_(np.array(g, dtype=object).T.tolist()))), dtype=np.int64).T
def lll(G):
    U = np.array(L_(pari.qflllgram(M_(G.tolist()))), dtype=np.int64); return U.T@G@U
def neighbour(G, v):
    I = np.eye(12, dtype=np.int64)
    if (v@G@v) % 8:
        x = next(I[i] for i in range(12) if (v@G@I[i]) % 2)
        v = v + 2*x
    assert (v@G@v) % 8 == 0
    c = (G@v) % 2; i0 = int(np.nonzero(c)[0][0])
    Kv = [I[i] if c[i] == 0 else I[i] + I[i0] for i in range(12) if i != i0] + [2*I[i0]]
    B2 = hnf_rows([2*r for r in Kv] + [v]); G2 = B2@G@B2.T; assert (G2 % 4 == 0).all()
    return lll(G2//4)
def inv(G):
    roots = int(pari('(G)->qfminim(G,2,,0)[1]')(M_(G.tolist())))
    n4 = int(pari('(G)->qfminim(G,4,,0)[1]')(M_(G.tolist())))
    return (roots, n4)
classes = []
def find(G):
    iv = inv(G)
    for i, (H, ivH, a) in enumerate(classes):
        if ivH == iv and pari.qfisom(M_(H.tolist()), M_(G.tolist())) != 0: return i
    return None
classes.append((lll(B0), inv(B0), None))
i = 0
pts = [np.array(v) for v in itertools.product((0, 1), repeat=12) if any(v)]
while i < len(classes):
    G = classes[i][0]
    A = pari.qfauto(M_(G.tolist())); order = int(A[0])
    gens = [np.array(L_(g), dtype=np.int64).T % 2 for g in A[1]]
    sing = [v for v in pts if (v@G@v) % 4 == 0]
    key = lambda v: int(''.join(map(str, v)), 2)
    idx = {key(v): j for j, v in enumerate(sing)}; par = list(range(len(sing)))
    def f(a):
        while par[a] != a: par[a] = par[par[a]]; a = par[a]
        return a
    for j, v in enumerate(sing):
        for g in gens:
            w = (v@g) % 2; k = idx[key(w)]; a, b = f(j), f(k)
            if a != b: par[a] = b
    reps = sorted(set(f(j) for j in range(len(sing))))
    classes[i] = (G, classes[i][1], order)
    new = 0
    for j in reps:
        N = neighbour(G, sing[j])
        if find(N) is None: classes.append((N, inv(N), None)); new += 1
    print(f'class {i}: |Aut| = {order}, (roots, vectors of norm <= 4) = {classes[i][1]}, {len(reps)} point orbits, {new} new classes', flush=True)
    i += 1
mass = sum(Fraction(1, c[2]) for c in classes)
print('classes:', len(classes), ' mass sum = ', mass, float(mass))
json.dump([dict(gram=c[0].tolist(), aut=c[2], roots=c[1][0], le4=c[1][1]) for c in classes], open('data_k0/genus.json', 'w'))
