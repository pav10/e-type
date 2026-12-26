#!/usr/bin/env python3
"""Rank 84: discriminants of Mordell-Weil lattices of supersingular Delsarte-type elliptic surfaces from the F-crystal
(eigenspaces of the torus action, Frobenius steps given by Hodge types / base-p digits).  HEURISTIC bookkeeping, calibrated
on known determinants (printed).  For an orbit of characters with steps h_i in {0,1,2} the Tate module is
sum p^(v_i - min v) W e_i, v_{i+1} = v_i + h_i - 1; sigma_0 = sum (v_i - min v), disc NS = p^(2 sigma_0).
 sigma_odd(p, m): y^2 = x^3 + t^m + 1, p >= 5 (characters (1/2, a/3, b/m); exact agreement with all known cases).
 sigma_2(m):      y^2 + y = x^3 + t^m, p = 2 (naive product crystal: overshoots Elkies' determinants by exactly
                  (rank)/2 in sigma_0 for q = 4, 16, 64; the corrected value is printed as a prediction only).
 jordan3(m):      y^2 = x^3 - x + t^m, p = 3: pi-adic steps = base-3 digit of b/m minus 1 (pi = sqrt(-3)); returns
                  sum of the walk exponents and the multiset of pi-exponents of the discriminant module of the
                  Mordell-Weil lattice (as a Z[w]-module).  Calibrated on m = 4 (E6^*), 5 (E8), 10, 28 (Leterrier).
usage: r84lit_artin.py"""
from fractions import Fraction as Fr
from math import gcd
def walk_len(types):
    v=0; vs=[]
    for h in types:
        vs.append(v); v+=h-1
    assert v==0, types
    m=min(vs); return sum(x-m for x in vs)
def sigma_odd(p,m):
    # y^2=x^3+t^m+1, char p>=5 ; characters (1/2,a/3,b/m), fourth = -sum nonzero
    d=6*m//gcd(6,m) if True else 0
    from math import lcm
    d=lcm(6,m)
    seen=set(); tot=0; n=0; ss=True
    for a in (1,2):
        for b in range(1,m):
            al=(Fr(1,2),Fr(a,3),Fr(b,m))
            s=sum(al)
            if s.denominator==1: continue
            if al in seen: continue
            orb=[];x=al
            while x not in seen:
                seen.add(x); orb.append(x); x=tuple((p*y)%1 for y in x)
            types=[int(sum(y)+((-sum(y))%1)-1) for y in orb]
            n+=len(orb)
            if sum(types)!=len(orb): ss=False; continue
            tot+=walk_len(types)
    return n,ss,tot
def sigma_2(m):
    # y^2+y=x^3+t^m char 2, m odd
    seen=set(); tot=0;n=0;ss=True
    for a in (1,2):
        for b in range(1,m):
            if (a,b) in seen: continue
            orb=[];x=(a,b)
            while x not in seen:
                seen.add(x);orb.append(x);x=(2*x[0]%3,2*x[1]%m)
            types=[(1 if u==1 else 0)+(1 if v<=(m-1)//2 else 0) for u,v in orb]
            n+=len(orb)
            if sum(types)!=len(orb): ss=False; continue
            tot+=walk_len(types)
    return n,ss,tot
from collections import Counter
def jordan3(m):
    """char 3, y^2 = x^3 - x + t^m (m | 3^nu + 1): pi-adic walk exponents"""
    seen=set(); w={}
    for b in range(1,m):
        if b in seen: continue
        orb=[];x=b
        while x not in seen: seen.add(x);orb.append(x);x=3*x%m
        v=0;vs=[]
        for y in orb:
            vs.append(v); v+=(3*y)//m-1
        assert v==0,(m,orb)
        mn=min(vs)
        for y,u in zip(orb,vs): w[y]=u-mn
    S=sum(w.values())
    ex=Counter(w[b]+w[m-b]-1 for b in range(1,m))
    return S,dict(sorted(ex.items()))
if __name__ == "__main__":
    print("== odd characteristic, y^2 = x^3 + t^m + 1: (number of characters, supersingular, sigma_0); det MW = p^(2 sigma_0)")
    for p, m, exp in ((41, 42, 12), (47, 48, 14), (83, 42, 12), (5, 42, 36), (29, 30, 8), (257, 258, 84)):
        print("  p=%d m=%d: %s   known det exponent %d" % (p, m, sigma_odd(p, m), exp))
    for p in (257, 773, 179, 467, 5):
        n, ss, s = sigma_odd(p, 43)
        print("  rank 84: p=%d m=43: supersingular %s, det p^%d, gamma (min 16) = %.4f" % (p, ss, 2 * s, 16 / p ** (2 * s / 84)))
    print("== characteristic 2, y^2 + y = x^3 + t^m (naive sigma_0, then corrected by -rank/2)")
    for m, exp in ((5, 0), (17, 16), (65, 120)):
        n, ss, s = sigma_2(m); print("  m=%d: rank %d naive 2 sigma_0 = %d, corrected %d, known det exponent %d" % (m, n, 2 * s, 2 * s - n, exp))
    n, ss, s = sigma_2(43); e = 2 * s - n
    print("  m=43: rank %d, predicted det 2^%d, gamma (if min = 16) = %.4f   [prediction, lattice not built]" % (n, e, 16 / 2 ** (e / 84)))
    print("== characteristic 3, y^2 = x^3 - x + t^m")
    for m in (4, 5, 7, 10, 28, 82, 43):
        S, ex = jordan3(m)
        print("  m=%d: rank %d, det MW = 3^%d, pi-exponents {value: count} = %s" % (m, 2 * (m - 1), 2 * S - (m - 1), ex))
