"""Higher rank Hermitian modules over the p-power cyclotomic field."""
from base import *
from etype.core import _kron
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
def short(G,target=14,block=25):
    k=min(range(len(G)),key=lambda i:G[i,i])
    if G[k,k]<=target:return int(G[k,k]),[int(v) for v in e(len(G))[k]]
    return bkz_shortest(G,block=block,target=target,input_coords=True)
def smallbin(r,signs=False):
    # c >= a with the off-diagonal chosen in a set of reps modulo a.
    N=(r+1)//4
    for a in range(1,math.isqrt(3*r//2)+1):
        for u,v in product(range(a),repeat=2):
            b,t=rootsign(u,a),rootsign(v,a)
            norm=b*b+b*t+N*t*t
            if (3+norm)%a:continue
            c=(3+norm)//a
            if c<a:continue
            Q,J=herm_to_z([[(a,0),(b,t)],[(b+t,-t),(c,0)]],(N,1))
            if mv(Q)!=2*a:continue
            yield a,b,t,c
def binreps(r):
    out=[];seen=[]
    for a,b,t,c in smallbin(r):
        K=Kd(r);Q,J=herm_to_z([[(a,0),(b,t)],[(b+t,-t),(c,0)]],K)
        if reprclass(Q,J,K,seen):out.append([a,b,t,c])
    return out
def build_h2(F,pars,h,details=False):
    a,b,t,c=pars;r=F.r;I=F.I;O=0*I
    B=b*I+t*F.J
    H=block2(a*I,B,(2*b+t)*I-B,c*I)
    D=block2(O,F.S,-F.S,O)*H
    P=dsum(F.B,F.B)*H
    assert gram(D,P)==3*P and D*D==-3*e(2*F.n)
    xs=[rootsign(q,r) for q in range(r) if (a+(2*b+t)*q+c*q*q)%r==0]
    for x in xs+([], [None])[c%r==0]:
        v=F.power(h);w=F.power(F.f-h)
        A=block2(v,O,x*v,w) if x is not None else block2(O,w,v,O)
        G0=gram(A,P)
        assert formok(G0,3),(pars,h,x)
        L=p.qflllgram(G0,1)
        W=A*L;G=gram(L,G0)
        U=W**-1*D*W*G**-1
        assert dualok(G,U)
        # Both cyclotomic multiplication and the index-two Galois subgroup are integral.
        gal=F.gal(int(p.znprimroot(F.m))**2)
        assert Z(W**-1*dsum(F.C,F.C)*W) and Z(W**-1*dsum(gal,gal)*W)
        if details:yield x,G,U,W
        else:yield x,G,U
def run_h2(m,r):
    F=Cyclo(m,r);pars=binreps(r)
    say('E',r,'binreps',pars)
    dest=OUT/'craig84';dest.mkdir(exist_ok=True)
    for par in pars:
        for h in range((F.f-1)//2,(F.f-1)//2-21,-1):
            for x,G,U in build_h2(F,par,h):
                name='-'.join(map(str,[m]+par+[h,x]))
                path=dest/(name+'.json')
                if path.exists():continue
                v,z=short(G)
                assert q(col(z),G)==v>0
                say(name,v)
                mkout(path,dict(G=ml(G),U=ml(U),norm=v,vector=z,m=m,herm=par,h=h,x=x,block=25))
if __name__=='__main__':
    for t in map(int,sys.argv[1:]):run_h2(t,43 if t==43 else 7)
