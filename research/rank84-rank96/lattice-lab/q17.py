"""Quaternionic lattices at the ramified prime 17."""
from verification_base import *
from functools import lru_cache
from itertools import product
from collections import Counter
from fractions import Fraction as Fr
import numpy as np
def arr(M):return np.array(M.python(),np.int64)
def vect(A):return col(sum(ml(A),[]))
def diag(M,n):return p.matdiagonal([M]*n) if False else (M if n==1 else dsum(M,diag(M,n-1)))
@lru_cache(None)
def module():
    f=read(IN/'ns17.json')
    G,z,y,w,D=[mat(f[j]) for j in ('G','z','y','w','D')]
    D/=f['den']
    assert w**2+w+1==0 and D*w==w**2*D and D**2==-17
    assert gram(w,G)==G and gram(D,G)==17*G
    assert D*z==z*D and D*y==y*D and w*z==z*w and w*y==y*w
    U=(1-w)*(1-D)/3
    O=[e(32),w,D,U]
    assert all(Z(M) for M in O)
    X=p.Mat([vect(a) for a in O])
    idx=[int(i)-1 for i in p.matindexrank(X)[0]]
    def sample(X):return p.Mat([col([w[i]for i in idx]) for w in X])
    A=sample(X)**-1
    def coords(R):
        Y=p.Mat([vect(a) for a in R]);T=A*sample(Y)
        assert X*T==Y and Z(T)
        return T
    B=mat([[int(p.trace(G**-1*tr(a)*G*b)/16) for b in O]for a in O]);assert det(B)==17**2
    rights=[coords([x*a for x in O]) for a in O]
    lefts=[coords([a*x for x in O]) for a in O]
    return G,z,y,O,B,rights,lefts
def initial(m=3):
    G,z,y,O,B,R,A=module()
    return diag(B,m),[diag(x,m) for x in R],e(4*m)
def forms(G,R):return [G]+[G*a for a in R[1:]]
def check(G,R,H):
    return Z(H) and gram(H,G)==G and all(H*x==x*H for x in R)
def aut(G,R):
    u,T=p.qfauto(forms(G,R))
    assert all(check(G,R,t) for t in T)
    return int(u),list(T)
def nb2(G,R,f,mode=False):
    m=len(G)
    B2=p.Mod(G,2)
    y=p.lift(p.Mod(f,2))
    a,b=y[0],y[1]
    M=tr(y)*G
    T=p.Mod(M,2)
    rows=[int(i)-1 for i in p.matindexrank(T)[1]]
    assert len(rows)==2
    K=p.matconcat([p.lift(p.matker(T)),2*e(m)])
    U=p.Mat([e(m)[i]for i in rows])
    V=p.lift(p.Mod(U,2)*(T*U)**-1)
    assert gram(y,B2)==0 and is_even(gram(y,G)/2)
    q=gram(y,G)/2
    out=[]
    for u in [0,1]:
        C=mat([[int(q[0,0]//2)%2,u],[(int(q[0,1])+u)%2,int(q[1,1]//2)%2]])
        X=y+2*V*C
        assert is_even(gram(X,G)/4)
        P=p.mathnf(p.matconcat([K*2,X]))/2
        H=gram(P,G);Z0=p.qflllgram(H,1);P*=Z0;H=gram(Z0,H)
        W=P**-1
        E=[W*x*P for x in R]
        assert Z(H) and is_even(H) and det(H)==det(G) and all(Z(h) for h in E)
        out.append((H,E,P))
    return out
def submods(R):
    m=len(R[0])
    # Take a rank-one idempotent modulo two.
    AA=[arr(a) for a in R]
    j=next(a for a in (sum(v*z for v,z in zip(u,AA))%2 for u in product(range(2),repeat=4))
           if np.any(a) and np.array_equal(a@a%2,a) and not np.array_equal(a,np.eye(m,dtype=np.int64)))
    X=p.lift(p.matimage(p.Mod(mat(j.tolist()),2)))
    assert len(X)*2==m
    L=[]
    for coeff in list(product([0,1],repeat=len(X)))[1:]:
        w=X*col(coeff)
        Y=p.lift(p.matimage(p.Mod(p.Mat([a*w for a in R]),2)))
        assert len(Y)==2
        L.append(Y)
    return L
def test():
    G,R,A=initial(3)
    say('gram',G,'operators',module()[5])
    a,T=aut(G,R);say('aut',a,len(T))
    L=submods(R);say(len(L))
    for x in L[::14]:
        for H,E,U in nb2(G,R,x):
            say('aut',aut(H,E)[0],'norm',p.qfminim(H,None,1)[1])
if __name__=='__main__':test()
