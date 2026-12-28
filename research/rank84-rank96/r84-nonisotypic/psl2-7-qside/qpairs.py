"""Match Q-side pairs (W, M) against the t = 6 stage-3 candidates L_P (PLAN_stage3 §5b).

L_Q = A6⊗W + X'⊗M, 2M ⊂ W ⊂ M, [M:W] = 2^k.  log2|D(L_Q)_2| = 6 v2(det W) - 6k must equal log2|D(L_P)_2| = 6l.
A pair is found from whichever side has the smaller determinant exponent and is enumerated:
  from W  (e_W = l + k): M = W + ½S, S ⊂ W/2W of dim k inside the radical of b mod 2 (so β(M,W) ⊂ Z);
  from √2M (e_M = l - k + 6): W = preimage of T ⊂ M/2M of dim 6-k with β integral on W.
Filters on both: min W >= 8, min √2M >= 8, qside_ok (3-part, 2-exponent <= 5 for W, <= 4 for √2M, dual condition).
Writes data_wenum/qpairs.json: for each L_P candidate (datum, index) the matching (k, W, M) with L_Q pattern."""
import sys, os, json, itertools, collections
import numpy as np
import cypari2
pari = cypari2.Pari()
sys.argv = [a for a in sys.argv] + ['--qside']
import wenum2
from wenum2 import tomat, tonp, qside_ok
HERE = os.path.dirname(os.path.abspath(__file__))
exec(open(f'{HERE}/qside_ords.py').read().split('def ords_LQ')[0].split('import v6_types')[0])   # kron, A6
import v6_types as V
# X' basis (A6 coordinates), as in qside_ords.py
src = open(f'{HERE}/qside_ords.py').read()
exec(src[src.index('def xprime'):src.index('Xp = xprime()')])
Xp = xprime()

def ords(G):
    c = collections.Counter(); l = 0
    for x in pari.matsnf(G):
        x = int(x); v = 0
        while x % 2 == 0: x //= 2; v += 1
        if v: c[v] += 1; l += v
    return l, dict(sorted(c.items()))

def subspaces(n, k):
    """all k-dim subspaces of F_2^n as reduced row echelon bases (lists of int bitmasks)"""
    out = []
    for piv in itertools.combinations(range(n), k):
        free = [(i, j) for i in range(k) for j in range(n) if j > piv[i] and j not in piv]
        for bits in itertools.product((0, 1), repeat=len(free)):
            rows = [1 << piv[i] for i in range(k)]
            for (i, j), b in zip(free, bits):
                if b: rows[i] |= 1 << j
            out.append(rows)
    return out
SUB = {k: subspaces(6, k) for k in range(7)}
vec = lambda r: [(r >> j) & 1 for j in range(6)]

def LQ_gram(GM, Wb):
    """GM: Gram of M (rational, β), Wb: 6x6 integer matrix, columns = basis of W in M-coords"""
    cols = pari.matconcat([kron(pari.matid(6), Wb), kron(Xp, pari.matid(6))])
    d = pari.denominator(cols); H = pari.mathnf(cols*d)/d
    return H.mattranspose()*kron(A6, GM)*H

def pairs_from_W(GW, k):
    """GW integer Gram of W; yields (GM, Wb) with M = W + ½S"""
    Gm2 = tonp(GW) % 2
    rad = [r for r in range(1, 64) if not ((Gm2 @ np.array(vec(r))) % 2).any()]
    for S in SUB[k]:
        if not all(any(True for _ in [0]) and (r in rad) for r in S): continue
        # M basis: W basis plus ½ s
        gens = pari.matconcat([pari.matid(6)] + [pari.matrix(6, 1, vec(r))/2 for r in S])
        d = pari.denominator(gens); Mb = pari.mathnf(gens*d)/d          # M in W-coords
        GM = Mb.mattranspose()*GW*Mb
        Wb = Mb**-1                                                     # W in M-coords
        yield GM, Wb

def pairs_from_M(G2M, k):
    """G2M integer Gram of √2M; GM = G2M/2; W = preimage of T (dim 6-k) in M/2M with β integral"""
    GM = G2M/2
    for T in SUB[6 - k]:
        gens = pari.matconcat([2*pari.matid(6)] + [pari.matrix(6, 1, vec(r)) for r in T])
        Wb = pari.mathnf(gens)
        if pari.denominator(Wb.mattranspose()*GM) != 1: continue          # β(W, M) ⊂ Z (hence β integral on W)
        yield GM, Wb

def ok_pair(GM, Wb):
    GW = Wb.mattranspose()*GM*Wb
    if int(pari.qfminim(GW, 7, 0)[0]) > 0: return False
    if not qside_ok(GW, 8, 5): return False
    G2M = 2*GM
    if int(pari.qfminim(G2M, 7, 0)[0]) > 0: return False
    return qside_ok(G2M, 8, 4)

def main():
    have = {}
    for e in range(9, 16):
        f = f'{HERE}/data_wenum/W_D{27*2**e}_m8_n6_qside.json'
        if os.path.exists(f): have[e] = [tomat(np.array(G)) for G in json.load(open(f))]
    print('available e:', {e: len(v) for e, v in have.items()}, flush=True)
    LP = []
    for i in (4, 5):
        d = json.load(open(f'{HERE}/../psl2-7-operator/data_stage3/k0_{i}.json'))
        for j, c in enumerate(d['candidates']):
            o = c['ords']; o = collections.Counter(o) if isinstance(o, list) else collections.Counter({int(a): b for a, b in o.items()})
            LP.append(dict(datum=i, idx=j, log2D=c['log2D'], ords=dict(sorted(o.items()))))
    pats = collections.defaultdict(list)
    for p in LP: pats[(p['log2D'], str(p['ords']))].append(p)
    found = collections.defaultdict(list); coverage = {}
    for l in sorted(set(p['log2D']//6 for p in LP)):
        for k in range(0, 7):
            eW, eM = l + k, l - k + 6
            src = None
            if k == 0: src = ('W', eW) if eW in have else None
            elif k == 6: src = ('M', eM) if eM in have else None
            else:
                if eW in have and (eM not in have or eW <= eM): src = ('W', eW)
                elif eM in have: src = ('M', eM)
            coverage[(l, k)] = src
            if src is None: continue
            n = 0
            for G in have[src[1]]:
                gen = pairs_from_W(G, k) if src[0] == 'W' else pairs_from_M(G, k)
                for GM, Wb in gen:
                    if not ok_pair(GM, Wb): continue
                    GQ = LQ_gram(GM, Wb)
                    assert pari.denominator(GQ) == 1 and all(int(GQ[i, i]) % 2 == 0 for i in range(36)), 'L_Q not even'
                    L, o = ords(GQ)
                    n += 1
                    if L != 6*l: print('  !! log mismatch', l, k, L); continue
                    for p in pats.get((L, str(o)), []):
                        found[(p['datum'], p['idx'])].append(dict(k=k, GM=str(GM), Wb=str(Wb), ords=o))
            print(f'l = {l}, k = {k}: from {src}, {n} admissible pairs; matches so far {sum(len(v) for v in found.values())}', flush=True)
    print('uncovered (l, k):', [lk for lk, s in coverage.items() if s is None])
    json.dump(dict(coverage={f'{a},{b}': s for (a, b), s in coverage.items()},
                   matches={f'{a},{b}': v for (a, b), v in found.items()}), open(f'{HERE}/data_wenum/qpairs.json', 'w'))
    print('L_P candidates with a Q-side match:', len(found), sorted(found))

if __name__ == '__main__':
    main()
