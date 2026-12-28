"""Enumerate all positive definite integral lattices of rank n with min >= m and determinant exactly D, up to isometry.

Dual-shortest flag.  Let L_k have rank k, det d_k, and let u be a shortest vector of L_k^#.  Then L_{k-1} = L_k ∩ u^⊥ is a
primitive sublattice with det d_{k-1} = d_k |u|^2 <= gamma_k d_k^{(k-1)/k} (Hermite on L_k^#), and min L_{k-1} >= m,
so d_{k-1} >= m^{k-1}/gamma_{k-1}^{k-1}.  Conversely L_k = L_{k-1} + Z(x + y), x in L_{k-1}^# (class mod L_{k-1}),
y ⊥ L_{k-1} with |y|^2 = t = d_k/d_{k-1}, and |x|^2 + t in Z.
Upper windows: hi_n = D, hi_{k-1} = gamma_k hi_k^{(k-1)/k}; per lattice also d_k >= (d_{k-1}/gamma_k)^{k/(k-1)}.
Exact gamma_k^k for k <= 8: 1, 4/3, 2, 4, 8, 64/3, 64, 256.

Usage: python3 wenum.py D [m=8] [n=6]   -> data_wenum/W_D{D}_m{m}.json"""
import sys, os, json, time, math
from fractions import Fraction as Fr
import cypari2
pari = cypari2.Pari(); pari.allocatemem(2*10**9)
GK = {1: Fr(1), 2: Fr(4, 3), 3: Fr(2), 4: Fr(4), 5: Fr(8), 6: Fr(64, 3), 7: Fr(64), 8: Fr(256)}   # gamma_k^k
gam = lambda k: float(GK[k])**(1.0/k)

def red(G):
    U = pari.qflllgram(G); return U.mattranspose()*G*U
def has_short(G, m):
    return int(pari.qfminim(G, m - 1, 0)[0]) > 0
def invariants(G, m):
    v = pari.qfminim(G, m + 4, 0, 2)    # counts of vectors up to norm m+4 (flag 2: exact arithmetic)
    cnt = [0]*(m + 5)
    for j in range(int(pari.matsize(v[2])[1])):
        x = v[2][:, j]; cnt[int((x.mattranspose()*G*x)[0, 0])] += 1
    return (str(pari.matdet(G)), tuple(cnt[m:]), str(pari.matsnf(G)))

class Store:
    def __init__(self, m): self.m = m; self.buckets = {}; self.items = []
    def add(self, G):
        G = red(G); inv = invariants(G, self.m)
        for H in self.buckets.get(inv, []):
            if pari.qfisom(H, G) != 0: return False
        self.buckets.setdefault(inv, []).append(G); self.items.append(G); return True

def classes(G):
    """representatives x (column vectors, rational) of L^#/L, with x ~ -x identified"""
    k = int(pari.matsize(G)[0]); Gi = G**-1
    S = pari.matsnf(G, 1); U, V, Dm = S[0], S[1], S[2]     # U G V = Dm
    ds = [int(Dm[i, i]) for i in range(k)]
    # L^#/L: x = Gi * z, z in Z^k mod G Z^k; via SNF: z = U^-1 * (c_i) with c_i mod d_i
    Ui = U**-1
    reps = []; seen = set()
    def rec(i, c):
        if i == k:
            z = Ui*pari.matrix(k, 1, c); x = Gi*z
            # canonical reduce mod L (coordinates in [0,1))
            xr = pari.matrix(k, 1, [x[j, 0] - pari.floor(x[j, 0]) for j in range(k)])
            key = str(xr); neg = pari.matrix(k, 1, [(-x[j, 0]) - pari.floor(-x[j, 0]) for j in range(k)])
            if key in seen or str(neg) in seen: return
            seen.add(key)
            # nearest-plane-ish shortening: round coordinates
            xs = pari.matrix(k, 1, [xr[j, 0] - pari.round(xr[j, 0]) for j in range(k)])
            reps.append(xs); return
        for a in range(ds[i]): rec(i + 1, c + [a])
    rec(0, [])
    return reps

def extend(G, lo_next, hi_next, k, m, final_D=None):
    """all rank-k lattices L_{k-1}=G + Z(x+y) with det in window"""
    dk1 = pari.matdet(G); out = []
    dmin = max(Fr(lo_next), Fr(int(dk1))**k if False else Fr(0))
    lowk = (float(dk1)/gam(k))**(k/(k - 1.0))                 # d_k >= (d_{k-1}/gamma_k)^{k/(k-1)}
    for x in classes(G):
        q = (x.mattranspose()*G*x)[0, 0]
        if final_D is not None:
            t = pari(final_D)/dk1; a = q + t
            if pari.denominator(a) == 1: out.append((x, t))
            continue
        a = int(pari.floor(q)) + 1
        while True:
            t = a - q; dk = t*dk1
            if float(dk) > hi_next * (1 + 1e-12): break
            if float(dk) >= max(lo_next, lowk) * (1 - 1e-12): out.append((x, t))
            a += 1
    res = []
    for x, t in out:
        k1 = int(pari.matsize(G)[0])
        col = G*x
        Gn = pari.matconcat([pari.matconcat([G, col]), pari.matconcat([col.mattranspose(), pari.matrix(1, 1, [(x.mattranspose()*G*x)[0, 0] + t])]).mattranspose()]) if False else None
        rows = [[G[i, j] for j in range(k1)] + [col[i, 0]] for i in range(k1)]
        rows.append([col[i, 0] for i in range(k1)] + [(x.mattranspose()*G*x)[0, 0] + t])
        Gn = pari.matrix(k1 + 1, k1 + 1, [e for r in rows for e in r])
        if pari.denominator(Gn) != 1: continue
        if has_short(Gn, m): continue
        res.append(Gn)
    return res

def run(D, m=8, n=6, log=print):
    hi = {n: float(D)}
    for k in range(n, 1, -1): hi[k - 1] = gam(k)*hi[k]**((k - 1.0)/k)
    lo = {k: m**k/float(GK[k]) for k in range(1, n + 1)}
    log(f'D = {D}, m = {m}: windows ' + ', '.join(f'{k}:[{lo[k]:.0f},{hi[k]:.1f}]' for k in range(1, n + 1)))
    level = [pari.matrix(1, 1, [d]) for d in range(m, int(math.floor(hi[1] + 1e-9)) + 1)]
    for k in range(2, n + 1):
        st = Store(m); t0 = time.time()
        for G in level:
            for Gn in extend(G, lo[k], hi[k], k, m, final_D=D if k == n else None):
                st.add(Gn)
        level = st.items
        log(f'  rank {k}: {len(level)} classes ({time.time()-t0:.0f}s)')
    return level

if __name__ == '__main__':
    D = int(sys.argv[1]); m = int(sys.argv[2]) if len(sys.argv) > 2 else 8; n = int(sys.argv[3]) if len(sys.argv) > 3 else 6
    here = os.path.dirname(os.path.abspath(__file__)); os.makedirs(f'{here}/data_wenum', exist_ok=True)
    res = run(D, m, n, log=lambda s: print(s, flush=True))
    json.dump([[[int(G[i, j]) for j in range(n)] for i in range(n)] for G in res], open(f'{here}/data_wenum/W_D{D}_m{m}_n{n}.json', 'w'))
