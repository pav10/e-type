from base import *
from functools import lru_cache
from itertools import product
from math import gcd
from fractions import Fraction as Q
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
@lru_cache(None)
def pre(r,b,sm,n):
    B=list(eta_lists(r,b,sm,n))
    if not B:return None
    lock=[(h,i) for h in range(4) for i in range(8)]
    if not sm:lock+=[(h,i) for h in [2,3] for i in range(9,n,2)]
    un=[(h,i) for i in range(8,n) for h in (2,3,0,1) if (h,i) not in lock]
    seq=lock+un
    M=p.Mat([col([row[h][i] for row in B]) for h,i in seq])
    piv=[int(i)-1 for i in p.matindexrank(M)[1]]
    assert len(piv)==len(B)
    J=p.Mat([M[i] for i in piv])**-1*M
    return J,seq,piv,len(lock)
def cases(r,a,s,sm,n=21):
    b=a%2
    z=pre(r,b,sm,n)
    if not z:return
    J,seq,piv,h=z
    U=[j for j in piv if j>=h]
    for v,w in product([1,-1],repeat=2):
        u=p(3)**((a-b)//2);t=p(2)**((s-r)//2)
        c=[p(1),v*u,w*t,u*t]
        if s==r and w<0:continue
        first=lambda i:1/c[seq[i][0]] if seq[i][1]==0 else 0
        Y=p.Mat([col([first(i) for i in piv])]+[e(len(piv))[j]/c[seq[i][0]] for j,i in enumerate(piv) if i>=h])
        Z=tr(Y)*J
        if any(Z[0,i]!=first(i) for i in range(h)):continue
        A=[[None]*n for _ in range(4)]
        for j,(l,i) in enumerate(seq):
            A[l][i]=c[l]*Z[j]
        yield (v,w),[seq[j] for j in U],A
def test(r,a,s,sm):
    out=[]
    for z,U,A in cases(r,a,s,sm):
        C=[x for B in A for x in B]+[x-y for i in range(2) for x,y in zip(A[i],A[i+2])]
        if s==r:C+=[y-x for i in range(2) for x,y in zip(A[i],A[i+2])]
        if any(x[0]<0 and max(x)<=0 for x in C):continue
        if not U and any(t[0]%2 for B in A for t in B[1:]):continue
        out.append((z,len(U)))
    return out
def go():
    A=read(OUT/'prime-types84.json')['2']
    for r in range(30,43):
        ok=[]
        for s,aa in A[str(r)]:
            for a in aa:
                if a>r//2:continue
                for sm in [0,2]:
                    z=test(r,a,s,sm)
                    if z:ok.append((s,a,sm,z))
        say(r,len(ok),ok)
if __name__=='__main__':
    for h in (X,Y,U,V):
        say(ords(h))
        if h in [U,V]:say([rho(h,d) for d in [1,3,4,12]])
    go()
