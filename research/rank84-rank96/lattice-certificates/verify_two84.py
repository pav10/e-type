"""Exact rank and determinant bounds for the smaller involution eigenspace.
Requires cypari2. All eliminations use rational arithmetic.
"""
from base import *
from functools import lru_cache
from itertools import product
from math import gcd
from fractions import Fraction as Q
from verify_odd import gamma_power
D=(1,2,3,4,6,12);N=12
X=(-2,5,0,-2,0,0);Y=(0,0,-2,0,5,-2)
U=(3,-7,-1,2,1,2);V=(-1,3,3,-2,-9,6)
def mix(x,y,i,j):return tuple(i*a+j*b for a,b in zip(x,y))
def ords(t):return tuple(sum(Q(N*gcd(c,v)**2*r,24*gcd(c*c,N)*v) for v,r in zip(D,t)) for c in D)
def left(d,v):return D.index(v*d//gcd(v,d)**2)
def rot(t,d):return tuple(t[left(d,v)] for v in D)
def phase(d,v):
    g=gcd(d,v);j=d*v//(g*g)
    A=1;B=pow(d,-1,N//d)
    a,c,b=g*A,N//(g*j),d*B//g
    assert gcd(c,b)==1
    return Q(a+b,12*c)-sum((Q(i,c)-Q(1,2))*(Q(i*b%c,c)-Q(1,2)) for i in range(1,c))-Q(1,4)
@lru_cache(None)
def rho(t,d):
    a=sum(x*phase(d,v) for x,v in zip(t,D));r=Q(1)
    for v,x in zip(D,t):r*=Q(gcd(v,d))**(-x)
    assert a.denominator==1
    b=Q(math.isqrt(r.numerator),math.isqrt(r.denominator))
    assert b*b==r
    return (-1)**(a.numerator%2)*b
@lru_cache(None)
def eta(t,n):
    h=sum(i*x for i,x in zip(D,t))
    assert not h%24 and h>=0
    h//=24
    a=[0]*h+[1]+[0]*n
    for i in range(1,n-h):
        e=sum(x for j,x in zip(D,t) if i%j==0)
        if not e:continue
        # expansion by generalized binomial coefficients
        b=a[:]
        y=1
        for j in range(1,(n-h-1)//i+1):
            y=y*(j-1-e)//j
            if not y:break
            for l in range(h+i*j,n):b[l]+=y*a[l-i*j]
        a=b
    return a[:n]
def eta_lists(r,b,sm,n):
    h2=(3*r-2*b)//4-sm
    h6=(r+2*b)//4-sm
    if min(h2,h6)<0:return []
    h=mix(X,Y,r-b,b)
    for j in range(h2+h6+1):
        i=min(j,h2)
        z=mix(U,V,i,j-i)
        w=mix(h,z,1,1)
        ret=[]
        for d in [1,3,4,12]:
            t=rot(w,d)
            e=rho(U,d)**i*rho(V,d)**(j-i) if d>1 else 1
            ret.append([e*v for v in eta(t,n)])
        yield ret
def cusp(c,v):
    g=gcd(c,v);h=v//g;C=c//g;B=int(c==2);w=12//gcd(12,c*c)
    d0=pow(h,-1,C)
    b0=(h*d0-1)//C
    t=g*B-b0
    shift=Q(t,h)
    ph=Q(h+d0,12*C)-sum((Q(i,C)-Q(1,2))*(Q(i*d0%C,C)-Q(1,2)) for i in range(1,C))-Q(1,4)+shift/12
    assert g*w%h==0 and shift.denominator<=2
    return ph,h,g*w//h,(-1)**int(shift*2%2)
def factor(c,r):
    c0=Q(1);e=0;h=0;v=0
    for x,d in zip(r,D):
        a,b,n,s=cusp(c,d)
        c0*=Q(b)**(-x)
        e+=x*a
        h+=Q(x*n,24)
        if n==1:v-=x*s
    t=Q(math.isqrt(c0.numerator),math.isqrt(c0.denominator))
    if t*t!=c0:t=("sqrt",c0)
    return e,t,h,v
@lru_cache(None)
def extra(r,b):
 h2=(3*r-2*b)//4-2;h6=(r+2*b)//4-2
 u=2**r;z=[[] for _ in range(4)]
 for n in range(h2+h6+1):
    i=min(n,h2);j=n-i
    a=(p(2)**r)*p(12)**(-i)*p(-4)**(-j)
    t=p(2)**r*p(4)**(-n)
    for d in (0,1):
        def v(a,x,m):return (1 if d==x else m if d==x+1 else 0)*a
        z[d].append(v(a,h2-i,3*n));z[d+2].append(v(t,h6-j,-n))
 return z
def limits(r):
 for s in range(r%2,r+1,2):
    for a in range(r//2+1):
        if gamma_power(r)*2**s*3**a>=16**r:yield a,s
@lru_cache(None)
def matrix(r,b,kind):
    n=30
    B=list(eta_lists(r,b,2 if kind else 0,n));assert B
    seq=[(h,j) for h in range(4) for j in range(8)]
    if not kind:seq.extend((h,j) for h in [2,3] for j in range(9,n,2))
    M=p.Mat([col([row[h][i] for row in B]) for h,i in seq])
    if kind:M=p.matconcat([M,p.Mat(list(map(col,extra(r,b))))])
    idx=[int(i)-1 for i in p.matindexrank(M)[1]]
    assert len(idx)==len(B),(r,b,kind,len(idx),len(B))
    inv=p.Mat([M[i] for i in idx])**-1
    A=inv*M
    non=[i for i in range(len(A)) if i not in idx]
    rest=p.Mat([A[i] for i in non])
    test=p.Mat([col([row[h][i] for row in B]) for h in range(4) for i in range(8,n)])
    return idx,non,len(A),rest,inv*test
def ok(r,a,s,kind,info=False):
    b=a%2
    idx,non,m,rest,test=matrix(r,b,kind)
    u=p(3)**((a-b)//2);v=p(2)**((s-r)//2)
    signs=[(1,1),(1,-1),(-1,1),(-1,-1)]
    tags=[(0,0),(2,0),(-2,0),(0,2),(0,-2)] if kind else [()]
    pfs=[];labs=[]
    for i,j in signs:
      for h,k in product(tags,repeat=2):
        c=[p(1),i*u,j*v,u*v]
        t=([1/c[x//8] if x<32 and x%8==0 else 0 for x in range(m-4*kind)]+[q/u for q in h]+list(k))
        pfs.append(t);labs.append((c,h,k))
    F=p.Mat([col([y[i] for i in idx]) for y in pfs])
    if non:
        X=tr(rest)*F
        valid=[j for j,w in enumerate(X) if all(w[i]==pfs[j][h] for i,h in enumerate(non))]
    else:valid=range(len(labs))
    if not valid:return []
    good=[]
    for j in valid:
        c,h,k=labs[j]
        w=tr(test)*F[j];q=len(w)//4
        D=[[w[q*i+x]*z for x in range(q)] for i,z in enumerate(c)]
        if any(v<0 or v%2 for x in D for v in x):continue
        if any(x>y or (s==r and x<y) for i in range(2) for x,y in zip(D[2+i],D[i])):continue
        good.append((list(map(str,c)),h,k))
    return good
def run():
    assert __debug__
    assert ords(U)==(0,-1,0,0,0,1) and ords(V)==(0,0,0,0,-1,1)
    assert ords(X)==(0,Q(3,4),0,0,Q(1,4),0) and ords(Y)==(0,Q(1,4),0,0,Q(3,4),0)
    assert factor(2,U)==(0,Q(1,12),-1,3) and factor(2,V)==(1,Q(1,4),0,3)
    assert factor(6,U)==(0,Q(1,4),0,-1) and factor(6,V)==(0,Q(1,4),-1,-1)
    assert factor(2,X)[1:]==(2,Q(3,4),0)
    assert factor(2,Y)[1:]==(("sqrt",Q(4,3)),Q(1,4),0)
    assert factor(6,X)[1:]==(2,Q(1,4),0) and factor(6,Y)[1:]==(2,Q(3,4),0)
    counts=[];seen=0
    for r in range(1,38):
        for kind in [0,1]:
            for a,s in limits(r):
                z=ok(r,a,s,kind)
                seen+=1
                if z:counts.append((r,a,s,kind,len(z)))
    assert counts==[(36,18,36,0,1),(36,18,36,1,3)],counts
    say("Involution cases",seen,"with solutions through rank 37",counts)
if __name__=="__main__":run()
