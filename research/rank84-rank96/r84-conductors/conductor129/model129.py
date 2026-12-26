"""Conductor 129, local models and generator certificate. See notes129.md."""
from fractions import Fraction
from functools import lru_cache
from math import comb, isqrt
from cypari2 import Pari

if not __debug__:
    raise RuntimeError('Assertions required')
p = Pari()
p.allocatemem(500000000,silent=True)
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


def matrix(L):
    return p.matrix(len(L),len(L[0]),[int(x) for r in L for x in r])


def congruences(n,rows,modulus):
    if not rows:
        return p.matid(n)
    Y = matrix(rows).mattranspose().mathnfmodid(modulus)
    B = modulus*Y.mattranspose()**-1
    assert B.denominator()==1 and (matrix(rows)*B/modulus).denominator()==1
    return B


def trgram(periods):
    n = 14 if periods else 42
    f = 3 if periods else 1
    return matrix([[ (2 if i//n==j//n else -1) * (43*(i%n==j%n)-f)
               for j in range(2*n)] for i in range(2*n)])


def small_exact(G,bound):
    """All nonzero vectors up to a squared length using rational LDL pivots."""
    n = len(G)
    A = [[Fraction(int(t)) for t in r] for r in G.python()]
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


def prove_generator():
    levels = {(s,i):1 for s in (1,2) for i in range(7)}
    levels[1,1],levels[2,0]=2,2
    levels[2,1],levels[1,0]=0,0
    rows,m = evaluations(levels,True)
    B = congruences(28,rows,m)
    assert B.matdet()==7**28
    G = B.mattranspose()*trgram(True)*B/49
    assert G.denominator()==1
    U = G.qflllgram()
    assert abs(U.matdet())==1
    R = U.mattranspose()*G*U
    vectors = list(small_exact(R,28))
    print('degree 28 generator test, nonzero norm ≤28:',len(vectors),flush=True)
    assert not vectors, 'need a different prime or generator proof'


def models():
    for b in range(3):
        for a in range(-3,4):
            if b or a <= 0:
                yield a,b


def model(a,b):
    """Columns of B and Gram G for I=P^a Pbar^(1-a) (Q/Qbar)^b.
    A vector Bv encodes the numerator in O_E, denominator (1-z)^u 7^b.
    """
    u = max(-a,a-1,0)
    rows43 = []
    for w,e in [(36,a+u),(6,1-a+u)]:
        assert 0 <= e < 42
        for j in range(e):
            row = [comb(i,j)*(-1)**j%43 for i in range(42)]
            rows43.append(row+[w*t%43 for t in row])
    levels = {(s,i):b for s in (1,2) for i in range(7)}
    levels[1,0],levels[2,0] = 2*b,0
    rows7,m = evaluations(levels,False)
    allrows = [[x*m for x in r] for r in rows43] + [[x*43 for x in r] for r in rows7]
    B = congruences(84,allrows,43*m)
    assert B.matdet()==(43**(1+2*u))*(7**(84*b))
    lam = matrix([[int(i==j)-int(i//42==j//42 and i%42==j%42+1)+int(i//42==j//42 and j%42==41)
                   for j in range(84)] for i in range(84)])
    U = lam**(-u)*B/(7**b)
    G = U.mattranspose()*trgram(False)*U/43
    assert G.denominator()==1 and all(G[i,i]%2==0 for i in range(84))
    assert G.matdet()==3**42
    return B,G


if __name__=='__main__':
    prove_generator()
