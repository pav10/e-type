from verification_base import *
from collections import Counter
from itertools import product
import numpy as np
def model():
    f=read(IN/'ctchecks.json');G=mat(f['G'])
    H=[mat(x) for x in f['aut']]
    random.seed(18)
    for trial in range(500):
        a=e(12)
        for i in range(12):a*=random.choice(H)
        if a**7==e(12) and a!=1:break
    assert a**7==1 and gram(a,G)==G and a!=1
    Z=a-1
    B=p.matconcat([Z])
    V=p.lift(p.Mod(B,7));W=V
    U=[]
    for x in e(12):
        if p.matrank(p.Mod(p.matconcat([W,p.Mat(x)]),7))==10+len(U):continue
        U.append(x);W=p.matconcat([W,p.Mat(x)])
        if len(U)==2:break
    T=p.lift(p.Mod(sum((Z**k)*p((-1)**(k+1))/k for k in range(1,6)),7))
    A=p.Mat(U)
    Q=p.lift(p.Mod(p.matconcat([T**k*A for k in range(6)]),7))
    assert p.matrank(p.Mod(Q,7))==12
    return a,T,Q,G
def low(G,Q,j,bound):
    Y=p.mathnf(p.matconcat([p.Mat(list(Q)[2*j:]),7*e(12)]))
    assert det(Y)==7**(2*j)
    Y*=p.qflllgram(gram(Y,G),1)
    u,_,W=p.qfminim(gram(Y,G),bound,2000000)
    assert u==2*len(W)
    x=np.array((Y*W).python(),np.int64)
    nn=(x*(np.array(G.python(),np.int64)@x)).sum(axis=0)
    R=np.array(p.lift(p.Mod(Q,7)**-1).python(),np.int64)
    C=R@x%7
    assert not np.any(C[:2*j,:])
    q=7**np.arange(len(C)-2*j)
    m=np.full(7**(12-2*j),9999)
    m[0]=0
    np.minimum.at(m,q@C[2*j:],nn)
    np.minimum.at(m,q@((-C[2*j:])%7),nn)
    return m,nn,C,x
if __name__=='__main__':
    a,T,Q,G=model()
    print('form',p.lift(p.Mod(gram(Q,G),7)))
    for j in (5,4,3):
        m,nn,C,x=low(G,Q,j,70 if j==3 else 112)
        say('low',j,len(nn),Counter(m.tolist()))
        if j==5:say(m.reshape(7,7))
