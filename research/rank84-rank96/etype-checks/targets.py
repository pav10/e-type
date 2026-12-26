"""Cross-check 100 coefficients using the classical divisor sums for A2 and E8."""
from math import gcd
from functools import reduce
import sys
sys.path.insert(0,'.')
from etype.theta import extremal_theta

N = 100
one = [1]+[0]*(N-1)

def product(a,b):
    return [sum(a[i]*b[k-i] for i in range(k+1)) for k in range(N)]

def power(a,r):
    out = one
    while r:
        if r%2: out = product(out,a)
        r //= 2
        a = product(a,a)
    return out

for n,level,rank,kiss in [(84,3,2,119421161244),(96,1,8,565866362880)]:
    def count(d):
        return 6*(0,1,-1)[d%3] if level==3 else 240*d**3
    theta = [1]+[sum(count(d) for d in range(1,k+1) if k%d==0) for k in range(1,N)]
    delta = [0,1]+[0]*(N-2)
    for step in (1,level):
        for i in range(step,N,step):
            for _ in range(24//(level+1)):
                for j in range(N-1,i-1,-1):
                    delta[j] -= delta[j-i]
    weight=24//(level+1)
    f=power(theta,n//rank)
    for j in range(1,1+n//(2*weight)):
        basis=product(power(theta,(n-2*weight*j)//rank),power(delta,j))
        f=[x-f[j]*y for x,y in zip(f,basis)]
    g,minimum=extremal_theta(n,level)
    assert f[:len(g)]==g and f[minimum//2]==kiss and min(f)>=0
    print(n,minimum,kiss,'gcd of coefficients 1..99',reduce(gcd,f[1:]))
