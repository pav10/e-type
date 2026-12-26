from base import *
from functools import lru_cache
from itertools import product
from collections import Counter
from fractions import Fraction as Fr
import numpy as np
def arr(M):return np.array(M.python(),np.int64)
def vect(A):return col(sum(ml(A),[]))
def diag(M,n):return M if n==1 else dsum(M,diag(M,n-1))
def data(typ):
    f=read(IN/f'mix{typ}.json')
    return [mat(f[k])for k in ('G','S','T')]
@lru_cache(4)
def structure(typ='P'):
    G,S,T=data(typ);f=read(IN/f'mixend{typ}.json')
    Q=list(map(mat,f['basis']))
    B=mat(f['E'])
    units=[sum(t*a for t,a in zip(c,Q))*s for s in [1,-1]for c in f['units']]
    assert len(units)==12
    J=next(x for x in units if x**2==-1)
    w=next(x for x in units if x**2+x+1==0)
    assert J*w==w**2*J
    if typ=='P':
        Q=[e(32),w,J,w*J]
        B=diag(mat([[2,-1],[-1,2]]),2)
    else:
        U=p.Mat([vect(G*Y-tr(Y)*G) for Y in Q])
        V=p.matkerint(U)
        for c in V:
            A=sum(t*a for t,a in zip(c,Q) if t)
            R=2*A-p.trace(A)/16
            if R**2==17:break
        assert R**2==17 and R*T==T*R and R*S==S*R and Z((1+R)/2)
        assert tr(G*R)==G*R
        for sign in [-1,1]:
            Y=G*(17+sign*4*R)/17
            if Z(Y) and det(Y)==1:
                assert is_even(Y)
                if sign==-1: R=-R
                G=Y
                break
        else:raise ArithmeticError('twist')
    X=p.Mat([vect(a)for a in Q])
    idx=[int(i)-1 for i in p.matindexrank(X)[0]]
    def sample(X):return p.Mat([col([w[i]for i in idx]) for w in X])
    A=sample(X)**-1
    def coords(R):
        Y=p.Mat([vect(a)for a in R]);C=A*sample(Y)
        assert X*C==Y and Z(C)
        return C
    rights=[coords([x*a for x in Q])for a in Q]
    assert det(B)==(9 if typ=='P' else 17**4)
    return G,S,T,Q,B,rights
def init(typ='P',n=3):
    _,_,_,Q,B,R=structure(typ)
    return diag(B,n),[diag(x,n)for x in R],e(n*len(Q))
def rad(m):
    f=read(IN/f'Pnew{m}.json')
    G,S,T=map(lambda a:mat(f[a]),['G','S','T'])
    V=p.lift(p.matker(p.Mod(tr(p.matconcat([tr(G),tr(T-1)])),17)))
    assert len(V)==2*m
    U=tr(V)*G*S*V/17
    assert Z(U)
    B=p.lift(p.Mod(U,17));assert p.Mod(B+tr(B),17)==0 and det(B)%17
    i=[int(i)-1 for i in p.matindexrank(p.Mod(V,17))[0]]
    A=p.lift(p.Mod(tr(p.Mat([e(len(G))[j] for j in i])),17))
    D=p.lift(p.Mod(A*V,17)**-1*A)
    assert p.Mod(D*V-1,17)==0
    W=mat(f['W'])/f['den']
    return G,S,T,V,D,B,W
def autos(m):
    f=read(IN/f'Pnew{m}.json')
    P=mat(f['P'])/int(f['den'])
    O=structure()[3]
    G,S,T,V,D,B,W=rad(m)
    def lift(A):
        def row(i):
            return p.matconcat([sum(A[i*4+k,j*4]*w for k,w in enumerate(O))for j in range(m)])
        Y=tr(p.matconcat([tr(row(i))for i in range(m)]))
        X=W**-1*Y*W
        assert Z(X) and gram(X,G)==G and X*T==T*X and X*S==S*X
        b=p.lift(p.Mod(D*X*V,17))
        assert p.Mod(X*V-V*b,17)==0 and p.Mod(gram(b,B)-B,17)==0
        return X,b
    return [lift(P*mat(a)*P**-1)for a in f['aut']]
def hommod(A0,B0,l=3):
    n=len(A0[0]);m=len(B0[0])
    A,B=[[p.Mod(x,l)for x in L]for L in [A0,B0]]
    for v in list(e(n))+[col([random.randrange(l)for i in range(n)])for _ in range(20)]:
        C=[p.Mod(v,l)];W=[p.Mod(e(m),l)]
        for x,y in zip(C,W):
            if len(C)==n:break
            for a,b in zip(A,B):
                if p.matrank(p.Mat(C+[a*x]))==len(C)+1:
                    C.append(a*x);W.append(b*y)
        if len(C)==n:break
    assert len(C)==n
    I=p.Mat(C)**-1
    X=p.Mod(e(m),l)
    for a,b in zip(A,B):
        E=I*a*p.Mat(C)
        for j,w in enumerate(W):
            Z=(b*w-sum(k*h for k,h in zip(E[j],W) if k))*X
            if Z==0:continue
            X*=p.matker(Z)
    maps=[p.Mat([h*y for h in W])*I for y in X]
    assert all(u*a==b*u for a,b in zip(A,B) for u in maps)
    return list(map(p.lift,maps))
def anti(A,B,maps):
    m=arr(A)%3;h=arr(B)%3
    X=np.array([arr(M)%3 for M in maps])
    assert len(X)==8
    C=np.array(list(product(range(3),repeat=len(X))),np.int32)
    # use the 8 x 8 coefficient forms a few entries at a time
    for i in range(len(m)):
        M=X[:,:,i]@h
        for j in range(i,len(m)):
            U=M@X[:,:,j].T%3
            v=(((C@U)*C).sum(axis=1)+m[i,j])%3
            C=C[v==0]
            if len(C)<=720:break
        if len(C)<=720:break
    Q=C@X.reshape(len(X),-1)%3;Y=Q.reshape(-1,len(m),len(m))
    Y=Y[~np.any((Y.transpose(0,2,1)@h@Y+m)%3,axis=(1,2))]
    return Y
def red(A,V):
    W=p.Mod(V,3)
    Y=p.matinverseimage(W,A*W)
    assert W*Y==A*W
    return p.lift(Y)
@lru_cache(1)
def mixed():
    G,S,T,V,D,B,W=rad(2)
    H,J,K,O,H0,R=structure('Q')
    E=p.lift(p.matker(p.Mod(G,3)))
    assert len(E)==32
    A=gram(E,G)/3
    assert Z(A) and det(A)%3
    return G,S,T,H,J,K,E,A
