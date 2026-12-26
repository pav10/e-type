"""Coset match (6,10) in the binary graph gluings, using P48 as two Leech factors."""
from base import *
from etype.core import _kron
from functools import lru_cache
@lru_cache(maxsize=1)
def coord():
    data=read(IN/'P48.json')
    G,H,J,T,R=map(mat,[data[h] for h in ['G','Leech','Jh','T','R']])
    L=_kron(J,e(4));M=_kron(e(24),R)
    P=-(L+M-1)*(2*L-1);W=p.mathnf(P)
    W*=p.qflllgram(gram(W,_kron(H,T))/121,1)
    assert gram(W,_kron(H,T))==121*G
    C=p.matinverseimage(W,p.Mat([P[4*j+k] for k in (0,2) for j in range(24)]))
    assert Z(C) and abs(det(C))==1
    G0=gram(C,G)
    A=H**-1*mat([[int(G0[i,j+24]) for j in range(24)] for i in range(24)])
    assert Z(A) and gram(A,H)==3*H
    assert G0==p('(g,a)->matconcat([2*g,g*a;a~*g,2*g])')(H,A)
    return G,H,A,C
def lifts(g,y,n,b=2,ct=1):
    d=len(g);W=p.mathnf(p.matconcat([b*e(d),p.Mat(y)]),4)[0]
    Z0=gram(W,g);V=p.qflllgram(Z0,1)
    r,_,X=p.qfminim(gram(V,Z0),n,ct)
    if not r:return []
    return [v for v in W*V*X if p.Mod(v-y,b)==0]
def pairs(num=80,seed=770):
    G,H,A,C=coord()
    rng=random.Random(seed)
    pool=p.qfminim(H,4,98280)[2]
    say('pool',len(pool))
    out=[]
    for i in range(num):
        y=pool[rng.randrange(len(pool))]
        zs=lifts(H,A*y,8,2,24)
        z=zs[rng.randrange(len(zs))]
        v=C*col(list((z-A*y)/2)+list(y))
        assert q(v,G)==6
        out.append(list(map(int,v)))
    mkout(IN/'p48mins.json',out)
    say('generated',len(out))
def test48():
    G,H,A,C=coord();f=mat(read(IN/'glue-H.json')[0]['f'])
    for u in read(IN/'p48mins.json')[:20]:
        c=p.lift(p.Mod(f*col(u),2));t=time.monotonic()
        alarm(4)
        try:
            v=lifts(G,c,10)
        except AlarmInterrupt:say('inconclusive');break
        finally:cancel_alarm()
        say('lifts',len(v),round(time.monotonic()-t,3))
if __name__=='__main__':
    pairs(220)
    test48()
