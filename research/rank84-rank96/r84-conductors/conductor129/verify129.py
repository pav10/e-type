"""Conductor 129 with a split order-three normalizer, exact certificate."""
from collections import Counter
from pathlib import Path
import json
from fractions import Fraction
from functools import lru_cache
from math import comb, isqrt

if not __debug__:
    raise RuntimeError('Run with assertions')
ONE = (1,0,0,0,0,0)
ZERO = (0,0,0,0,0,0)
H = (1,6,36)
COS = tuple(tuple(u*pow(3,j,43)%43 for u in H) for j in range(14))
assert len({j for c in COS for j in c}) == 42


def mul(x,y,m):
    # T^6 = 3, irreducible over F7. Values are six integer coordinates.
    v = [0]*6
    for i,a in enumerate(x):
        for j,b in enumerate(y):
            v[(i+j)%6] += a*b*(1 if i+j<6 else 3)
    return tuple(x%m for x in v)


def power(x,n,m):
    r = ONE
    while n:
        if n%2:
            r = mul(r,x,m)
        n //= 2
        x = mul(x,x,m)
    return r


@lru_cache(None)
def roots(precision):
    m = 7**precision
    # Same choice of prime in every precision.
    for c in range(1,7):
        z = power((c,1,0,0,0,0),(7**6-1)//43,7)
        if z!=ONE:
            break
    assert z!=ONE and power(z,43,7)==ONE
    z = power(z,7**(6*(precision-1)),m)
    w = pow(2,7**(precision-1),m)
    assert power(z,43,m)==ONE and (w*w+w+1)%m==0
    return tuple(power(z,j,m) for j in range(43)),w


def evaluations(levels,periods):
    """Coordinate congruences over 7 after multiplying by the denominator."""
    prec = max(levels.values())
    if not prec:
        return [],1
    zs,w = roots(prec)
    mod = 7**prec
    rows = []
    chunks = COS if periods else [(i,) for i in range(42)]
    for (s,i),ell in levels.items():
        if not ell:
            continue
        v = pow(9,i,43)
        parts = [tuple(sum(zs[j*v%43][k] for j in c)%mod for k in range(6)) for c in chunks]
        cols = parts + [tuple(x*pow(w,s,mod)%mod for x in c) for c in parts]
        rows.extend([[x*7**(prec-ell)%mod for x in r] for r in zip(*cols)])
    return rows,mod


def small_exact(G,bound):
    """All nonzero vectors up to a squared length using rational LDL pivots."""
    n = len(G)
    A = [[Fraction(int(t)) for t in r] for r in G]
    for i in range(n):
        d = A[i][i]
        assert d > 0
        for j in range(i+1,n):
            A[i][j] /= d
        for j in range(i+1,n):
            for k in range(j,n):
                A[j][k] -= A[i][j]*d*A[i][k]
    z = [0]*n
    def visit(i,rem):
        if i<0:
            if any(z):
                yield tuple(z)
            return
        r = rem / A[i][i]
        c = sum((A[i][j]*z[j] for j in range(i+1,n)), Fraction(0))
        a,b = c.numerator,c.denominator
        u = isqrt((r.numerator*b*b)//r.denominator)
        for k in range(-((u+a)//b),1+(u-a)//b):
            z[i]=k
            yield from visit(i-1,rem-A[i][i]*(c+k)**2)
    yield from visit(n-1,Fraction(bound))


def det(A):
    A=[row[:] for row in A]
    prev=sign=1
    for i in range(len(A)-1):
        h=next(j for j in range(i,len(A)) if A[j][i])
        if h!=i:
            A[h],A[i]=A[i],A[h]
            sign*=-1
        for j in range(i+1,len(A)):
            for k in range(i+1,len(A)):
                A[j][k],r=divmod(A[i][i]*A[j][k]-A[j][i]*A[i][k],prev)
                assert r==0
        prev=A[i][i]
    return sign*A[-1][-1]


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def pair(x,y,f):
    def inner(u,v):
        return 43*dot(u,v)-f*sum(u)*sum(v)
    d=len(x)//2
    return 2*inner(x[:d],y[:d])+2*inner(x[d:],y[d:])-inner(x[:d],y[d:])-inner(x[d:],y[:d])


def verify_generator(basis):
    assert len(basis)==28 and all(len(v)==28 and all(type(i)==int for i in v) for v in basis)
    # 7 times the ratio of two conjugate norm-one ideals.
    levels={(s,i):1 for s in (1,2) for i in range(7)}
    levels[1,1],levels[2,0]=2,2
    levels[2,1],levels[1,0]=0,0
    rows,m=evaluations(levels,True)
    assert all(dot(r,v)%m==0 for r in rows for v in basis)
    assert abs(det(basis))==7**28
    gram=[[pair(v,w,3) for w in basis] for v in basis]
    assert all(z%49==0 for r in gram for z in r)
    gram=[[z//49 for z in r] for r in gram]
    assert next(small_exact(gram,28),None) is None
    print('29-component certified by the absence of nonzero vectors of norm <=28.')


def clear_denominator(v,u):
    # Multiply by (43/(1-zeta))^u in the full cyclic basis of length 43.
    x=v+[0]
    for _ in range(u):
        x=[sum((42-j)*x[(i-j)%43] for j in range(42)) for i in range(43)]
    return x


def verify_witness(entry):
    a,b=entry['a'],entry['b']
    num=entry['numerator']
    assert len(num)==84 and all(type(i)==int for i in num)
    u=max(0,-a,a-1)
    for w,e in ((36,a+u),(6,1-a+u)):
        assert (w*w+w+1)%43==0 and 0<=e<42
        for k in range(e):
            assert sum((num[i]+w*num[42+i])*comb(i,k) for i in range(k,42))%43==0
    levels={(s,i):b for s in (1,2) for i in range(7)}
    levels[1,0],levels[2,0]=2*b,0
    rows,m=evaluations(levels,False)
    assert all(dot(r,num)%m==0 for r in rows)
    x=clear_denominator(num[:42],u)+clear_denominator(num[42:],u)
    norm,rem=divmod(pair(x,x,1),43*(7**b*43**u)**2)
    assert not rem and 0<norm<16 and norm==entry['norm']
    print('a = %2d   b = %d   norm = %2d'%(a,b,norm))
    return norm


if __name__=='__main__':
    data=json.loads(Path(__file__).with_name('cert129.json').read_text())
    assert len({pow(3,j,43) for j in range(42)})==42
    assert len({pow(7,j,43) for j in range(6)})==6 and pow(7,3,43)==42
    assert len({(pow(9,j,43)*pow(7,i,43))%43 for i in range(6) for j in range(7)})==42
    assert len({(j*j*b)%29 for j in range(1,29) for b in (1,2)})==28
    verify_generator(data['generator_basis'])
    entries=data['witnesses']
    assert sorted((x['a'],x['b']) for x in entries)==sorted(
        (a,b) for a in range(-3,4) for b in range(3) if b!=0 or a<=0)
    counts=Counter(verify_witness(x) for x in entries)
    print('All 18 models excluded. Witness norms',dict(sorted(counts.items())))
