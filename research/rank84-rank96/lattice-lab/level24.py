from base import *
from fractions import Fraction as Q
from math import gcd
from itertools import product
from functools import lru_cache
import numpy as np
D=[1,2,3,4,6,8,12,24];N=24
M=mat([[p(N)*gcd(c,v)**2/(24*gcd(c*c,N)*v) for v in D] for c in D])
def make(s):
 b=s%2
 n=24-2*b
 B=[];J=(2*M)**-1
 den=int(p.denominator(J));T=np.array(ml(den*J),np.int64)
 offset=np.array([int(c in [2,4,6,12])*b for c in D],np.int64)
 def rec(total,j,vals):
    if not j:
        yield vals+[total];return
    for i in range(total+1):yield from rec(total-i,j-1,vals+[i])
 for i in range(n,-1,-1):
    found=[]
    for R in rec(n-i,6,[]):
        V=offset+2*np.array(R+[i],np.int64)
        a=T@V
        if np.any(a%den):continue
        t=list(map(int,a//den))
        if sum(x for v,x in zip(D,t) if v in (2,6,8,24))%2!=b or sum(x for v,x in zip(D,t) if v%3==0)%2:continue
        assert 2*M*col(t)==col(V.tolist()) and sum(t)==12
        found.append(tuple(t))
        if len(found)>=4:break
    B+=found
    say('order',i,'found',len(found))
 mkout(IN/f'eta24-{b}.json',B)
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
    T=p.Mat([col(eta(tuple(t),n)) for t in f])
    idx=[int(i)-1 for i in p.matindexrank(T)[1]]
    say('dim',len(idx),len(f));assert len(idx)==24-2*(s%2)
    B=[[img(f[i],s,d,n) for d in [1,3,8,24]] for i in idx]
    L=[(j,h) for j in range(4) for h in range(8 if j<2 else 4)]
    U=[(j,h) for j in range(4) for h in range(n)]
    A=mat([[w[j][h] for w in B] for j,h in L])
    G=mat([[w[j][h] for w in B] for j,h in U])
    say('rank',p.matrank(A))
    for a,b in product([-1,1],repeat=2):
        signs=[1,a,b,-1]
        Y=p.matinverseimage(A,col([signs[j]*int(h==0) for j,h in L]))
        if not len(Y):continue
        K=p.matker(A)
        P=G*p.matconcat([Y,K])
        say('signs',a,b,'free',len(K))
        if len(K)<=2:
            for j in range(4):
                say(j,[list(v*signs[j]) for v in tr(P)[n*j+(8 if j<2 else 4):n*j+12]])
if __name__=='__main__':
    for s in [23,24]:
        if not (IN/f'eta24-{s%2}.json').exists():make(s)
        check(s)
