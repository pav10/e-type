from base import *
from collections import Counter
def data():
    obj=read(IN/'sl17.json')
    return [mat(obj[k]) for k in ('G','S','T','rho')]
def ranks():
    G,S,T,r=data()
    A=2-r
    X=G*A**-2
    say('rescale',p.denominator(X),p.matdet(X),is_even(X))
    for q in [3,17]:
        F=p.Mod(G,q);K=p.matker(F)
        print(q,'rad',len(K))
        for a in range(q):
            if (a**3-3*a+1)%q:continue
            W=p.matker(p.Mod(r-a,q))
            Y=p.matker((r-a)*K)
            say(a,len(W),len(Y))
    say('r',p.matdet(A),p.matdet(r))
    say('min diag',min(X[i,i] for i in range(96)))
if __name__=='__main__':ranks()
def cols(A):
    return p.Mat([A[int(i)-1] for i in p.matindexrank(A)[1]])
def spaces(X,S,T,r,k,verbose=False):
    V=p.matker(p.Mod(p.matconcat([tr(X),tr(r-k)]).mattranspose(),17))
    n=len(V);F=V*p.matker((T-1)*V)
    m=len(F)
    if verbose:say('radical',k,n,'highest weight',m)
    assert m==2
    for j in range(18):
        x=F[0]+j*F[1] if j<17 else F[1]
        W=p.Mat(x)
        while True:
            y=cols(p.matconcat([W,S*W,T*W]))
            if len(y)==len(W):break
            W=y
        Z0=p.lift(W)
        assert p.Mod(gram(Z0,X),289)==0 and len(W)*2==n
        yield Z0
def options():
    G,S,T,r=data();Q=G*(2-r)**-2
    assert Z(Q) and is_even(Q) and det(Q)==17**20
    L,R=[list(spaces(Q,S,T,r,k,True)) for k in (13,14)]
    return Q,S,T,r,L,R
def glue(Q,S,T,r,U,V,full=False):
    B=p.mathnf(p.matconcat([17*e(96),U,V]),4)[0]/17
    G=gram(B,Q)
    assert formok(G)
    L=p.qflllgram(G,1)
    G=gram(L,G);B*=L
    if full:
        H=B**-1
        assert Z(H*S*B) and Z(H*T*B) and Z(H*r*B)
    return G,B
