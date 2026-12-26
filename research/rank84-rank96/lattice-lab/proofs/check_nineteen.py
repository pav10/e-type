"""E8 projection obstruction for a fixed lattice of rank 6, determinant p^5."""
from math import isqrt
from collections import Counter
from functools import lru_cache
@lru_cache(None)
def vectors(n,d,b):
    if d==0:return [()] if n==0 else []
    h=isqrt(n)
    return [(a,)+u for a in range(-h+(h-b)%2,h+1,2) for u in vectors(n-a*a,d-1,b)]
def shell(norm):
    return [u for b in [0,1] for u in vectors(4*norm,8,b) if sum(u)%4==0]
def dot(a,b):
    k=sum(x*y for x,y in zip(a,b));assert k%4==0
    return k//4
def test(p):
    roots=shell(2);assert len(roots)==240
    u=(2,-2,0,0,0,0,0,0)
    h=(p+1)//2
    short=Counter()
    hits=0
    for v in shell(h):
        if dot(u,v)!=1:continue
        hits+=1
        vals=[]
        for z in roots:
            a,b=dot(u,z),dot(v,z)
            w=2*p-h*a*a+2*a*b-2*b*b
            assert w>=0 and w%2==0
            if w:vals.append(w)
        short[min(vals)]+=1
    print(p,hits,sorted(short.items()))
    assert hits and max(short)<10
if __name__=='__main__':
    test(11)
    test(19)
