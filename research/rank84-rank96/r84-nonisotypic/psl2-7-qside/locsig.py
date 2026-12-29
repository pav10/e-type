"""Local closure of the 2-glue signature screen for t = 6  (PLAN_stage3 §5h).

L_Q = A6⊗W + X'⊗M is additive in the pair (W ⊂ M): an orthogonal splitting M = ⊥ M_i with W = ⊥ (W ∩ M_i) gives
an S-stable splitting of L_Q, hence D_Q^y = ⊕ D_i^y, and sig(Σv_i) = Σ sig(v_i) (cross terms vanish).  So the
signature multiset of a sum is the convolution of the pieces' multisets.

Pieces (rank 1 and indecomposable rank 2; γ = 2β is the Gram of √2M, T ⊂ rad(γ mod 2), W = 2M + T):
  rank 1: 2^a<u>;  rank 2: 2^a H, 2^a A (all T), 2^a<u> ⊥ 2^b<v> with T = <e1+e2>  (a <= b; scales a, b <= 4).
Pieces whose L_Q is odd are dropped (an odd diagonal survives in any orthogonal sum).
Dynamic programming over total rank 6 with states (signature multiset, ords of D) deduplicated, pruning
exponent > 3 and log2|D| > 72.  Output: all -Q signature classes of rank-6 sums matching an L_P pattern, per S4 class,
compared with the 34 P classes and with the 464 classes of the global screen (coverage test of the
rank<=2 decomposition).
Usage: python3 locsig.py"""
import sys, os, json, itertools, collections, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, f'{HERE}/../psl2-7-operator')
OUT = f'{HERE}/data_assembly'
import sigscreen as S

def piece_specs():
    out = []
    for a in range(5):
        s = 2**a
        for u in (1, 3, 5, 7):
            out.append(([[s*u]], []))
            if a >= 1: out.append(([[s*u]], [[1]]))
        for B in ([[0, s], [s, 0]], [[2*s, s], [s, 2*s]]):
            Ts = [[]] + ([[[1, 0]], [[0, 1]], [[1, 1]], [[1, 0], [0, 1]]] if a >= 1 else [])
            for T in Ts: out.append((B, T))
    for a in range(1, 5):
        for b in range(a, 5):
            for u in (1, 3, 5, 7):
                for v in (1, 3, 5, 7):
                    if a == b and v < u: continue
                    out.append(([[2**a*u, 0], [0, 2**b*v]], [[1, 1]]))
    return out

def piece_sig(gram, T, ci):
    """signature Counter (non-negated) of D(L_Q)_2^y, ords Counter, even flag, for the rank-r pair"""
    c = S.ctx(); pari, g2, words, gens = c['pari'], c['g2'], c['words'], c['gens']
    import antiiso as AI
    r = len(gram)
    G2 = pari.matrix(r, r, [x for row in gram for x in row]); GM = G2/2
    Wb = pari.mathnf(pari.matconcat([2*pari.matid(r)] + [pari.matrix(r, 1, t) for t in T]))
    if pari.denominator(Wb.mattranspose()*GM*Wb) != 1: return None
    cls = c['cls'][ci]; perm = g2.point_action(cls); g6 = [g2.rho6(perm(g)) for g in gens]
    Xp = g2.xprime(g6)
    cols = pari.matconcat([g2.kron(pari.matid(6), Wb), g2.kron(Xp, pari.matid(r))])
    den = pari.denominator(cols); Hq = pari.mathnf(cols*den)/den
    GQ = Hq.mattranspose()*g2.kron(g2.A7m(g2.A6G), GM)*Hq
    n = 6*r
    if pari.denominator(GQ) != 1 or any(int(GQ[i, i]) % 2 for i in range(n)): return 'odd'
    Hqi = Hq**-1
    def word6(w):
        M = np.eye(6, dtype=np.int64)
        for a in reversed(w): M = g6[a]@M
        return M
    acts = [Hqi*g2.kron(g2.A7m(word6(words[g])), pari.matid(r))*Hq for g in c['elts']]
    ords = collections.Counter()
    for x in pari.matsnf(GQ):
        x = int(x); v = 0
        while x % 2 == 0: x //= 2; v += 1
        if v: ords[v] += 1
    if not ords:
        return collections.Counter({(0,)*21: 1}), ords
    D = g2.Disc(GQ, acts)
    if D.r == 0: return collections.Counter({(0,)*21: 1}), ords
    Sy = AI.ydata(D)
    if Sy.k == 0: return collections.Counter({(0,)*21: 1}), ords
    sig, _ = S.signature(GQ, acts)
    return collections.Counter({tuple(k): v for k, v in sig}), ords

MODS = np.array([32] + [16]*20, dtype=np.int64)
def conv(A, B):
    out = collections.Counter()
    for ka, va in A.items():
        a = np.array(ka)
        for kb, vb in B.items():
            out[tuple(int(x) for x in (a + np.array(kb)) % MODS)] += va*vb
    return out

def fz(C): return tuple(sorted(C.items()))

def main():
    os.makedirs(OUT, exist_ok=True)
    specs = piece_specs()
    pats = set()
    for i in (4, 5):
        for cnd in json.load(open(f'{HERE}/../psl2-7-operator/data_stage3/k0_{i}.json'))['candidates']:
            o = cnd['ords']; o = collections.Counter(o) if isinstance(o, list) else {int(a): b for a, b in o.items()}
            pats.add(tuple(sorted(o.items())))
    Ph = set(v['h'] for v in json.load(open(f'{OUT}/sigs_P.json')).values()) | \
         set(v['h'] for v in json.load(open(f'{OUT}/sigs_P_unmatched.json')).values())
    SQ = json.load(open(f'{OUT}/sigs_Q.json'))
    Gh = {ci: set(v[ci]['h'] for v in SQ.values()) for ci in '01'}
    result = {}
    for ci in (0, 1):
        t0 = time.time(); pieces = []; nodd = 0
        for gram, T in specs:
            r = piece_sig(gram, T, ci)
            if r is None: continue
            if r == 'odd': nodd += 1; continue
            sig, ords = r
            if max(ords, default=0) > 3: continue
            pieces.append((len(gram), sig, ords, gram, T))
        # dedupe pieces by (rank, sig, ords)
        uniq = {}
        for p in pieces: uniq.setdefault((p[0], fz(p[1]), fz(p[2])), p)
        pieces = list(uniq.values())
        print(f'class {ci}: {len(pieces)} distinct even pieces ({nodd} odd dropped) ({time.time()-t0:.0f}s)', flush=True)
        states = {0: {(fz(collections.Counter({(0,)*21: 1})), ()): None}}
        for rho in range(1, 7):
            st = {}
            for r in (1, 2):
                if rho - r < 0: continue
                for (sigf, ordf) in states[rho - r]:
                    sigC = collections.Counter(dict(sigf)); oC = collections.Counter(dict(ordf))
                    for p in pieces:
                        if p[0] != r: continue
                        o2 = oC + p[2]
                        if sum(e*m for e, m in o2.items()) > 72: continue
                        key = (fz(conv(sigC, p[1])), fz(o2))
                        st[key] = None
            states[rho] = st
            print(f'  rank {rho}: {len(st)} states ({time.time()-t0:.0f}s)', flush=True)
        final = [(dict(s), dict(o)) for (s, o) in states[6]]
        cls = {}
        for s, o in final:
            if tuple(sorted(o.items())) not in pats: continue
            sig = S.neg(sorted([list(k), v] for k, v in s.items()))
            cls[S.h(sig)] = tuple(sorted(o.items()))
        hit = [hh for hh in cls if hh in Ph]
        cover = Gh[str(ci)] - set(cls)
        print(f'class {ci}: {len(cls)} local -Q classes on L_P patterns; matching a P class: {len(hit)}; '
              f'global classes NOT reproduced: {len(cover)} of {len(Gh[str(ci)])}', flush=True)
        result[ci] = dict(n_local=len(cls), hits=hit, missing_global=sorted(cover), classes=cls)
    json.dump({str(k): dict(n_local=v['n_local'], hits=v['hits'], missing_global=v['missing_global'],
                            classes={h: [list(x) for x in o] for h, o in v['classes'].items()})
               for k, v in result.items()}, open(f'{OUT}/locsig.json', 'w'))

if __name__ == '__main__':
    main()
