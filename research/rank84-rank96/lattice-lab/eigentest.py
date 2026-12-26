"""Short independent obstruction at 2 for the rational rank-42 module."""
from base import *
def odd_eigen(G,g):
    E=e(len(G))
    assert g**3==E and gram(g,G)==G
    T=E-g
    ids=p.matindexrank(T)[1]
    M=p.Mat([T[int(i)-1] for i in ids])
    W=p.matkerint(T)
    assert len(W)+len(M)==len(G)
    Y=[]
    for i,r in enumerate(M):
        if p.matrank(p.Mat(Y+[r,g*r]))>len(Y):
            Y.extend([r,g*r])
    assert len(Y)==len(M)
    X=p.Mat(Y[::2])
    R=tr(X)*G*X;L=tr(X)*G*g*X
    z=p('Mod(x,x^2+x+1)')
    P=2*R-z*L-z**2*tr(L)
    c=p.lift(p.matdet(P))
    assert p.poldegree(c)==0 and c!=0
    c=int(c)
    d=int(p.valuation(c,2))
    say('rank',len(G),'trace',p.trace(g),'eigen',len(X),'det',p.factor(c),'v_2 det',d,'fixed',p.factor(det(gram(W,G))))
    assert abs(det(G)*det(gram(W,G)))>0
    assert (p.valuation(det(G),2)-p.valuation(det(gram(W,G)),2)-2*d)%4==0
    return d,ml(X),c
def testU():
    P=read(IN/'u3sat.json');G=mat(P['G']);a,b,c=map(mat,P['gen'])
    h=(a*b*a*b*b)**2
    n,X,R=odd_eigen(G,h)
    assert n%2 and len(X[0])==12
    mkout(PR/'degree42.json',dict(G=ml(G),generators=P['gen'],X=X,det=R))
if __name__=='__main__':testU()
