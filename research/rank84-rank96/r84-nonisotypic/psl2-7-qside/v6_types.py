"""S-lattice types of V6 at p = 2, 3, 7 (PLAN_stage3 §6 step 1).
S = GL3(2) acting on the 7 nonzero vectors of F_2^3; V6 = sum-zero part of Q^7, A6 = sum-zero sublattice of Z^7.
For each p: the S-submodules of A6/pA6, then all S-stable lattices X with p^m A6 ⊂ X ⊂ A6 up to scaling (BFS)."""
import itertools, numpy as np, cypari2
pari = cypari2.Pari()
pts = [v for v in itertools.product((0, 1), repeat=3) if any(v)]
def permmat(g):
    P = np.zeros((7, 7), dtype=np.int64)
    for i, v in enumerate(pts):
        w = tuple((np.array(g)@np.array(v)) % 2); P[pts.index(w), i] = 1
    return P
gens7 = [permmat([[1, 1, 0], [0, 1, 0], [0, 0, 1]]), permmat([[0, 0, 1], [1, 0, 1], [0, 1, 0]])]
# basis of A6: e_i - e_7
Bas = np.array([[1 if j == i else (-1 if j == 6 else 0) for j in range(7)] for i in range(6)]).T   # 7x6 columns
def to6(P):
    X = np.linalg.lstsq(Bas.astype(float), (P@Bas).astype(float), rcond=None)[0]
    Xi = np.round(X).astype(np.int64); assert (Bas@Xi == P@Bas).all(); return Xi
G6 = [to6(P) for P in gens7]
Gram = Bas.T@Bas
# group closure size check
S = {np.eye(6, dtype=np.int64).tobytes()}; fr = [np.eye(6, dtype=np.int64)]
while fr:
    nf = []
    for X in fr:
        for g in G6:
            Y = g@X
            if Y.tobytes() not in S: S.add(Y.tobytes()); nf.append(Y)
    fr = nf
if __name__ == "__main__": print("|S| =", len(S))
def submodules_mod(p, gens, n):
    """all S-invariant subspaces of F_p^n (by spinning sums of cyclic submodules)"""
    def span(vs):
        M = pari.matrix(len(vs), n, [int(x) for v in vs for x in v]) if vs else None
        if M is None: return ()
        K = pari.matimage(pari.Mod(1, p)*M.mattranspose())
        cols = [tuple(int(pari.lift(K[i, j])) for i in range(n)) for j in range(int(pari.matsize(K)[1]))]
        H = pari.matrix(n, len(cols), [c[i] for i in range(n) for c in cols]) if cols else None
        if H is None: return ()
        R = pari.lift(pari.matimage(pari.Mod(1,p)*H))
        E = pari.mathnf(pari.matconcat([R, p*pari.matid(n)]))       # canonical: lattice R + pZ^n
        return tuple(tuple(int(E[i, j]) for j in range(n)) for i in range(n))
    def spin(v):
        vs = [np.array(v) % p]; ch = True
        while ch:
            ch = False
            cur = span([tuple(x) for x in vs])
            for x in list(vs):
                for g in gens:
                    y = (g@x) % p
                    if span([tuple(z) for z in vs] + [tuple(y)]) != cur: vs.append(y); ch = True; cur = span([tuple(z) for z in vs])
        return cur
    subs = set()
    for v in itertools.product(range(p), repeat=n):
        if any(v): subs.add(spin(v))
    # sums
    ch = True
    while ch:
        ch = False; L = list(subs)
        for a in L:
            for b in L:
                c = pari.mathnf(pari.matconcat([pari.matrix(n, n, [x for r in a for x in r]), pari.matrix(n, n, [x for r in b for x in r])]))
                key = tuple(tuple(int(c[i, j]) for j in range(n)) for i in range(n))
                if key not in subs: subs.add(key); ch = True
    return subs
if __name__ == "__main__":
  for p in (2, 3, 7):
      subs = submodules_mod(p, G6, 6)
      dims = sorted(6 - int(round(np.log(abs(np.linalg.det(np.array(s, dtype=float))))/np.log(p))) for s in subs)
      print(f"p = {p}: {len(subs)} proper+improper S-submodules of A6/pA6 (as lattices between pA6 and A6), dims {dims}")
