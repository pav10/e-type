"""Numerical part of fixed-space restrictions with rational bounds on gamma_d^d."""
from fractions import Fraction as F
from math import factorial
import json
from pathlib import Path
if not __debug__:raise RuntimeError('Run without -O')
def herm(d):
    # Only even dimensions occur. Blichfeldt, exact d=4,6,
    # Cohn-Elkies table 3 upper bounds rounded up by 0.00001, exact d=24.
    if d==0:return F(1)
    assert d%2==0
    if d==4:return F(4)
    if d==6:return F(64,3)
    if d==24:return F(4**24)
    if d in (12,18):
        u={12:6280,18:16504}[d]
        return 4**d*F(u,100000)**2
    return F(200000,314159)**d*factorial(1+d//2)**2

def possibilities(q):
    possible=[]
    f=1
    while pow(3,f,q)!=1:f+=1
    for r in range(1,1+84//(q-1)):
        b=r*(q-1);a=84-b
        for s in range(min(r,a)+1):
            if (s-r)%2:continue
            for k in range(max(0,42-b),min(42,a)+1):
                if (42-k)%f:continue
                if ((3**k*q**s-(-1)**(a//2))%4):continue
                if min(3**k,3**(a-k))*q**s*herm(a)<16**a: continue
                if min(3**(42-k),3**(b-42+k))*q**s*herm(b)<16**b:continue
                possible.append((a,s,k))
    return possible
if __name__=='__main__':
    for q in (7,11,43):
        opts=possibilities(q)
        print('prime',q,'(fixed rank, glue exponent, fixed 3-exponent)',opts)
        if q==7:
            assert {a for a,s,k in opts}=={0,12}
            assert {(s,k) for a,s,k in opts if a and s<12}=={(10,6)}
        if q==11:assert opts==[(4,4,2)]
        if q==43:assert opts==[(0,0,0)]
