"""Build the real quadratic descent extensions and record exact witnesses."""
from fold13 import *
from etype.core import bkz_shortest
import numpy as np
def rand_basis(n):
    while True:
        B=mat([[random.randrange(13)for _ in range(n)]for _ in range(n)])
        if det(B)%13:return B
def maxiso():
    J=mat([[random.randrange(13)for _ in range(4)]for _ in range(4)])
    Y=tr(p.matconcat([e(4),J-tr(J)]))
    for i in range(4):
        if random.randrange(2):
            Z=tr(Y);x=Z[i];Z[i]=Z[i+4];Z[i+4]=x;Y=tr(Z)
    return p.lift(p.Mod(Y*rand_basis(4),13))
def build_constraints(H,U,W,V):
    perp=lambda B:p.lift(p.matker(p.Mod(tr(B),13))) if len(B) else e(8)
    return {0:e(8),1:perp(V),2:perp(W),3:H*U,4:H*W,5:H*V}
def block_test(i,j,F,C):
    a,g,A,H=restrict(F,C)
    assert det(g)==1 and Z(g) and min(int(g[k,k]) for k in range(len(g)))>0
    b=96//len(g)
    if b==3:assert is_even(g)
    w=min(range(len(g)),key=lambda x:g[x,x])
    y=e(len(g))[w];n=int(g[w,w])
    if n*b>8:
        n,X=bkz_shortest(g,block=34,target=8//b,input_coords=True)
        y=col(X)
    assert q(y,g)==n>0
    if n*b>8:return None
    v=a*y
    assert q(v,prep(i)[0])==13*n*b
    return [j,n*b,list(map(int,v))]
def complete(i,F,C):
    a,g,A,H=restrict(F,C)
    assert is_even(g) and det(g)==1
    G,t,z,_,_,_=prep(i)
    assert gram(a,G)==13*g
    m=a**-1
    assert Z(m*t*a) and Z(m*z*a)
    n,x=bkz_shortest(g,block=38,target=8,input_coords=True)
    assert q(col(x),g)==n
    return ['all',n,list(map(int,a*col(x)))],dict(G=ml(g),B=ml(a),x=x,i=i)
def run(i,nr=64):
    random.seed(1100+i)
    f0=fold(i,3,1);f1=fold(i,2,1);f2=fold(i,2,-1)
    key=OUT/'real13';key.mkdir(exist_ok=True)
    H=f0[3]
    out=[];hist=Counter();fallback=0;fresh=0
    start=time.time()
    for k in range(nr):
        U=maxiso();r=k%5;j=random.randrange(r+1)
        W=p.Mat(list(U)[:r]) if r else p.matrix(8,0)
        V=p.Mat(list(U)[:j]) if j else p.matrix(8,0)
        C=build_constraints(H,U,W,V)
        witness=block_test(i,3,f0,C)
        if witness is None:
            fresh+=1
            witness=block_test(i,2,f1,C)
        if witness is None:witness=block_test(i,-2,f2,C)
        if witness is None or k==0:
            l,desc=complete(i,fold(i,1,1),C)
            mkout(key/f'sample{i}-{k}.json',desc)
            if witness is None:witness=l;fallback+=1
        out.append([ml(U),r,j,witness]);hist[tuple(witness[:2])]+=1
    say(i,'no fixed root found',fresh,'full',fallback,hist,'in',round(time.time()-start,2))
    mkout(key/f'data{i}.json',out)
if __name__=='__main__':
    level()
    for i in map(int,sys.argv[1:]):run(i)
