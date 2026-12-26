"""Exact checks for the C43 x Dic3 exclusion. Run with Python 3.10+."""
import json
from pathlib import Path
from itertools import combinations

def det(M):
    a=[r[:] for r in M]
    prev=1
    sign=1
    for i in range(len(a)-1):
        if not a[i][i]:
            h=next(j for j in range(i+1,len(a)) if a[j][i])
            a[i],a[h]=a[h],a[i]
            sign=-sign
        pivot=a[i][i]
        assert pivot
        for j in range(i+1,len(a)):
            for k in range(i+1,len(a)):
                x=a[j][k]*pivot-a[j][i]*a[i][k]
                assert x%prev==0
                a[j][k]=x//prev
        prev=pivot
    return sign*a[-1][-1]

def relative(d):
    assert len({pow(3,i,43) for i in range(42)})==42
    n=21//d
    T=[[0]*n for _ in range(n)]
    for i in range(42):
        for j in range(n):
            t,r=divmod(i+j,n)
            T[r][j]-=(-1)**t*pow(3,i,43)
    a=(86 if d==1 else 2)*det(T)
    assert a%86**n==0
    return a//86**n

def checks():
    hh=[relative(d) for d in (1,3,7,21)]
    print("Relative class numbers for degrees 42, 14, 6, 2",hh)
    assert hh[0]==211 and all(h%211 for h in hh[1:])
    signs=[[1]*21]+[[((i*j)//43+j*(i-1))%2 for j in range(1,22)] for i in range(2,22)]
    rows=[sum(x<<j for j,x in enumerate(row)) for row in signs]
    for j in range(21):
        v=next(r for r in rows if r&(1<<j))
        rows=[r^(v if r&(1<<j) else 0) for r in rows]
    print("Independent real unit signatures",21)
    assert pow(6,43,173)==1
    lower=min(sum(((a-b+86)%173-86)**2 for a,b in combinations([c*pow(6,i,173)%173 for i in range(43)],2)) for c in range(1,173))
    assert lower>42*173**2
    print("Nonprincipality check",lower,">",42*173**2)
    assert {j*pow(a,5,211)%211 for a in range(1,211) for j in exponents}==set(range(211))
    print("Galois orbits cover 211 classes")

def mul(x,y):
    return [sum(x[i]*y[j-i] for i in range(43)) for j in range(43)]

def star(x):
    return [x[-i] for i in range(43)]

def tr(x):
    return 43*x[0]-sum(x)

def member(x,k):
    assert len(x)==42 and all(type(i) is int for i in x)
    if not k:return
    r=6
    for j in range(1,2*k):
        r=(r-(pow(r,43,173**(j+1))-1)*pow(43*r**42,-1,173**(j+1)))%173**(j+1)
    assert r%173==6 and pow(r,43,173**(2*k))==1
    for j in range(1,42):
        m=173**(2*k if j==1 else k)
        assert sum(a*pow(r,i*j,m) for i,a in enumerate(x))%m==0

def witness(k):
    a,b=json.loads(Path(__file__).with_name('w'+str(k)+'.json').read_text())
    member(a,k)
    member(b,k)
    inv=[42-j for j in range(43)]
    x=a+[0]
    y=b+[0]
    for _ in range(10):
        x=mul(x,inv)
        y=mul(y,inv)
    mix=[43]+[17*(1 if pow(i,21,43)==1 else -1) for i in range(1,43)]
    z=43*(tr(mul(x,star(x)))+2*tr(mul(y,star(y))))+tr(mul(mix,mul(y,star(x))))
    n,r=divmod(z,43*(173**k*43**10)**2)
    assert r==0 and 0<n<16 and n%2==0
    print("Twist exponent",k,"squared norm",n)

exponents=(0,1,2,3,4,6)
if __name__=='__main__':
    if not __debug__:raise RuntimeError("Enable assertions")
    checks()
    for k in exponents:witness(k)
