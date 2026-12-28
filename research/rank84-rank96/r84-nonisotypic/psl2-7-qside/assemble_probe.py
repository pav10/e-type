"""Assembly probe (PLAN_stage3 §5d): 7-glue statistics for matched (L_P, W, M).

T_P = L_P^S (rank 6).  D(L_P)_7 = D(T_P)_7 (the H-projector is 7-integral and V_P^H = V_1^6), D(L_Q)_7 = D(√42 W)_7.
For an anti-isometry φ: D(T_P)_7 -> D(√42W)_7, T_7 = T_P ⊕ √42W + graph φ ⊂ L, and exactly
    min T_7 = min(min T_P, min √42W, min_{c≠0} N_P(c) + N_Q(φc)),
N_P(c) = min norm in the coset c of T_P in its 7-dual, N_Q(d) = (6/7) min{|w|^2 : w ∈ d + 7W}.
This script computes both coset-minimum functions below 16 and the sizes of the 'short' sets.

Usage: python3 assemble_probe.py datum idx [match_number]"""
import sys, os, json, gzip, collections
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
OP = f'{HERE}/../psl2-7-operator'
sys.path.insert(0, OP)
import stage3 as s3
from stage3 import pari, lp, ALL

def fixed_sublattice(G, gens):
    """basis (columns) of {x : g x = x for all g} in Z^n"""
    n = int(pari.matsize(G)[0])
    A = pari.matconcat([(g - pari.matid(n)).mattranspose() for g in gens]).mattranspose()
    return pari.matkerint(A)

def p_dual(G, p):
    """basis (columns, rational coords) of L + (p-part of L^#)"""
    n = int(pari.matsize(G)[0]); Gi = G**-1; d = int(pari.denominator(Gi))
    dp = 1
    while d % p == 0: d //= p; dp *= p
    B = pari.matconcat([pari.matid(n), d*Gi]); den = pari.denominator(B)
    return pari.mathnf(B*den)/den

def coset_minima(G, Hb, bound):
    """G: Gram of L (basis Z^n); Hb: basis of an overlattice (columns, L-coords).  Returns
    {label: min norm < bound} over nonzero cosets, label = (den * Hb v) mod den with den = denominator(Hb)."""
    GH = Hb.mattranspose()*G*Hb; dg = int(pari.denominator(GH)); den = int(pari.denominator(Hb))
    sv = pari.qfminim(GH*dg, bound*dg - 1)
    n = int(pari.matsize(G)[0]); out = {}
    V = sv[2]; nv = int(pari.matsize(V)[1])
    for j in range(nv):
        v = pari.matrix(n, 1, [V[i, j] for i in range(n)]); nr = (v.mattranspose()*GH*v)[0, 0]
        y = Hb*v
        lab = tuple(int((den*y[i, 0]) % den) for i in range(n))
        if not any(lab): continue
        for sgn in (1, -1):
            l2 = tuple((sgn*x) % den for x in lab)
            if l2 not in out or nr < out[l2]: out[l2] = nr
    return out, pari.matsnf(Hb**-1)

def main():
    datum, idx = int(sys.argv[1]), int(sys.argv[2]); mnum = int(sys.argv[3]) if len(sys.argv) > 3 else 0
    cl = [c for c in json.load(open(f'{OP}/data_k0/k0_classes.json')) if c['survives']]
    c = cl[datum]; T = np.array(c['T'], dtype=np.int64)
    st = s3.Setup(np.eye(12, dtype=np.int64), T.T.copy())
    cand = json.load(open(f'{OP}/data_stage3/k0_{datum}.json'))['candidates'][idx]
    Xb = pari(cand['basis']); Xi = Xb**-1
    GL = Xb.mattranspose()*st.B*Xb
    gens = [Xi*st.act[ALL.index(g)]*Xb for g in (lp.Pg, lp.Yg, lp.Wg)]
    F = fixed_sublattice(GL, gens); GT = F.mattranspose()*GL*F
    print(f'L_P: rank {st.n}, det {pari.factor(pari.matdet(GL))}; T_P = L_P^S: rank {pari.matsize(GT)[0]}, '
          f'det {pari.factor(pari.matdet(GT))}, min {pari.qfminim(GT)[1]}')
    H7 = p_dual(GT, 7)
    NP, DmP = coset_minima(GT, H7, 16)
    print('  D(T_P)_7 SNF', DmP, '; cosets with N_P < 16:', len(NP),
          sorted(collections.Counter(str(v) for v in NP.values()).items())[:12])
    qp = json.load(gzip.open(f'{HERE}/data_wenum/qpairs.json.gz'))['matches'].get(f'{datum},{idx}', [])
    print(f'  {len(qp)} Q-side matches')
    if not qp: return
    m = qp[mnum]; GM = pari(m['GM']); Wb = pari(m['Wb']); GW = Wb.mattranspose()*GM*Wb
    print(f'  match {mnum}: k = {m["k"]}, W det {pari.factor(pari.matdet(GW))}')
    GQ = 42*GW
    H7q = p_dual(GQ, 7)
    NQ, DmQ = coset_minima(GQ, H7q, 16)
    print('  D(√42W)_7 SNF', DmQ, '; cosets with N_Q < 16:', len(NQ),
          sorted(collections.Counter(str(v) for v in NQ.values()).items())[:12])
    tot = 7**6 - 1
    print(f'  fraction short: P {len(NP)/tot:.4f}, Q {len(NQ)/tot:.4f}; expected violations for random φ ≈ '
          f'{sum(1 for a in NP.values() for b in NQ.values() if a + b < 16)/tot:.2f}')

if __name__ == '__main__':
    main()
