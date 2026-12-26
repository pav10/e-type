"""The rank-twelve block bound via the four exact-divisor cusps at level 24."""
from base import *
from fractions import Fraction as Q
from math import gcd
from itertools import product
from functools import lru_cache
import numpy as np
D=[1,2,3,4,6,8,12,24];N=24
M=mat([[p(N)*gcd(c,v)**2/(24*gcd(c*c,N)*v) for v in D] for c in D])
@lru_cache(None)
def eta(t,n):
    h=sum(i*x for i,x in zip(D,t))
    assert not h%24 and h>=0
    h//=24
    a=[0]*h+[1]+[0]*n
    for i in range(1,n-h):
        e=sum(x for j,x in zip(D,t) if i%j==0)
        if not e:continue
        b=a[:];y=1
        for j in range(1,(n-h-1)//i+1):
            y=y*(j-1-e)//j
            if not y:break
            for l in range(h+i*j,n):b[l]+=y*a[l-i*j]
        a=b
    return a[:n]
def phase(d,v):
    g=gcd(d,v);j=d*v//(g*g)
    A=1;B=pow(d,-1,N//d)
    a,c,b=g*A,N//(g*j),d*B//g
    assert gcd(c,b)==1
    return Q(a+b,12*c)-sum((Q(i,c)-Q(1,2))*(Q(i*b%c,c)-Q(1,2)) for i in range(1,c))-Q(1,4)
def img(t,s,d,n):
    u=sum(x*phase(d,v) for x,v in zip(t,D))
    q=Q((2**s if d%2==0 else 1)*(3**6 if d%3==0 else 1))
    T={}
    for x,v in zip(t,D):
        q*=Q(gcd(v,d))**(-x)
        T[v*d//gcd(v,d)**2]=x
    a=Q(math.isqrt(q.numerator),math.isqrt(q.denominator));assert q==a*a
    assert u.denominator==1,u
    y=a*(-1)**int(u%2)
    return [v*y for v in eta(tuple(T[j] for j in D),n)]

def check(s,n=25):
    f=read(IN/f'eta24-{s%2}.json')
    for t in f:
        assert sum(t)==12
        assert sum(x for v,x in zip(D,t) if v in (2,6,8,24))%2==s%2
        assert sum(x for v,x in zip(D,t) if v%3==0)%2==0
        orders=M*col(t)
        assert min(orders)>=0 and orders[0]%1==orders[7]%1==0
    T=p.Mat([col(eta(tuple(t),n)) for t in f])
    idx=[int(i)-1 for i in p.matindexrank(T)[1]]
    assert len(idx)==24-2*(s%2)
    B=[[img(f[i],s,d,n) for d in [1,3,8,24]] for i in idx]
    L=[(j,h) for j in range(4) for h in range(8 if j<2 else 4)]
    if s==24:L.extend((j,h) for j in [0,1] for h in range(9,n,2))
    A=mat([[w[j][h] for w in B] for j,h in L])
    assert p.matrank(A)==len(idx)
    success=[]
    for a,b in product([-1,1],repeat=2):
        signs=[1,a,b,-1]
        Y=p.matinverseimage(A,col([signs[j]*int(h==0) for j,h in L]))
        if not len(Y):continue
        success.append((a,b))
        assert s==24
        for i in (2,3):
            v=mat([w[i] for w in B]);R=signs[i]*tr(v)*Y
            assert list(R[:9])==[1,0,0,0,756,0,4032,0,20412]
            assert not any(R[1:25:2])
    assert success==([(-1,1)] if s==24 else [])
    say('rank 12, exponent',s,'space dimension',len(idx),'solutions',success)
if __name__=='__main__':
    assert __debug__
    gamma=4**12*Q(6280,100000)**2
    assert gamma*3**6*2**22<16**12 and gamma*3**5*2**24<16**12
    check(23);check(24)
