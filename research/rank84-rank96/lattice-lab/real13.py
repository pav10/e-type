from verification_base import *
import numpy as np
from collections import Counter
from fractions import Fraction as Fr
from itertools import product
from functools import lru_cache
def start():
    E=mat(read(IN/'E8-d23.json')[0]['G'])
    return dsum(E,E),p('matconcat([matrix(8,8),matid(8);matid(8),3*matid(8)])')
def verify(G,V):
    assert Z(G) and G==tr(G) and det(G)==1 and p.qfsign(G)==[16,0]
    assert Z(V) and G*V==tr(G*V) and V*V==3*V+e(16)
def autos(G,V):
    t=time.time()
    u=p.qfauto([G,G*V])
    a,g=int(u[0]),list(u[1])
    assert all(gram(x,G)==G and x*V==V*x for x in g)
    say('aut',a,len(g),round(time.time()-t,3));return a,g
def change(G,V,T):
    H=gram(T,G)
    B=p.qflllgram(H,1)
    S=T*B
    return gram(B,H),S**-1*V*S
def three_nb(G,V,x):
    # One prime above 3. x a singular line in the corresponding eigenspace.
    v=p.lift(p.Mod(x,3))
    i=next(i for i,u in enumerate(G*v) if u%3!=0)
    y=e(16)[i]
    s=int((q(v,G)//3)*(tr(v)*G*y))%3
    v+=3*s*y
    assert q(v,G)%9==0
    K=p.lift(p.matker(p.Mod(p.Mat(tr(v)*G),3)))
    X=p.mathnf(p.matconcat([3*K,9*e(16),p.Mat(v)]))
    J,U=change(G,V,X/3)
    verify(J,U)
    return J,U
def lines(G,V,sign):
    W=p.lift(p.matker(p.Mod(V-sign,3)))
    assert len(W)==8
    b=np.array(W.python(),np.int64);g=np.array(G.python(),np.int64)
    def choose(x):
        return min(x,tuple((-u)%3 for u in x))
    B=np.array(list(product(range(3),repeat=8)),np.int64)@b.T%3
    vv=B[((B@g)*B).sum(axis=1)%3==0]
    R={choose(tuple(v)) for v in vv[1:].tolist()}
    assert len(R)==1120
    return R
if __name__=='__main__':
    G,V=start();verify(G,V)
    a,g=autos(G,V)
    for i in range(4):
        x=col(random.choice(sorted(lines(G,V,1))))
        G,V=three_nb(G,V,x)
        a,g=autos(G,V)
