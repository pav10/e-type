"""Higher rank Hermitian modules over the p-power cyclotomic field."""
from base import *

from functools import lru_cache
from itertools import product
from collections import Counter
def block2(a,b,c,d):return p('(a,b,c,d)->matconcat([a,b;c,d])')(a,b,c,d)
def rootsign(v,r):
    z=v%r
    return min(z,z-r,key=abs)
def concat(A):return p.matconcat(A)
class Cyclo:
    def __init__(self,m,r):
        f=self.f=m//r
        n=self.n=m-f
        self.r,self.m=r,m
        self.I=I=e(n)
        def image(i):
            i=i%m
            return I[i] if i<n else -sum(I[a] for a in range(i-n,n,f))
        self.gal=lambda a:p.Mat([image(i*a) for i in range(n)])
        self.S=S=self.gal(-1)
        self.C=C=p.Mat([image(i+1) for i in range(n)])
        B=self.B=mat([[(int(i==j)-p(int((i-j)%f==0))/r) for i in range(n)] for j in range(n)])
        assert gram(S,B)==gram(C,B)==B and S*C*S==C**-1 and det(I-C)==r
        self.J=I+sum(C**(f*a) for a in sorted({i*i%r for i in range(1,r)})) if r%4==3 else None
        if self.J is not None:assert self.J**2-self.J+(r+1)//4==0
    @lru_cache(maxsize=None)
    def power(self,k):
        # The ideal (1-zeta)^k in the power basis, allowing negative exponents.
        n=self.n;r=self.r
        a,b=divmod(k,n)
        if not b:return self.I*p(r)**a
        # (p, (1-zeta)^k) = (1-zeta)^k for 0<k<phi(m).
        M=p.lift(p.Mod((self.I-self.C)**b,r))
        W=p.mathnf(concat([M,r*self.I]),4)[0]
        assert det(W)==r**b
        return W*p(r)**a
