from mix13 import *
from hom import colflat,reshape
def endo(gens,d):
    n=len(gens[0]);C=[e(n)[0]];W=[e(n)]
    for x,y in zip(C,W):
        for a in gens:
            if len(C)==n:break
            if p.matrank(p.Mat(C+[a*x]))==len(C)+1:
                C.append(a*x);W.append(a*y)
    assert len(C)==n
    B=p.Mat(C)**-1
    images=e(n)
    for a in gens:
        A=B*a*p.Mat(C)
        for j,op in enumerate(W):
            if len(images)==d:break
            E=a*op-sum(z*w for z,w in zip(A[j],W) if z)
            z=E*images
            if z==0:continue
            images*=p.matker(z)
    assert len(images)==d
    def recover(y):return p.Mat([op*y for op in W])*B
    U=p.Mat([colflat(recover(y)) for y in images])
    w=p.denominator(U)
    R=tr(U*w);L=p.matrix(d,0)
    for j in range(0,len(R),100):
        L=p.mathnf(p.matconcat([L,p.Mat(list(R[j:j+100]))]),4)[0]
    S=(U*w)*tr(L)**-1
    maps=[reshape(y,n) for y in S]
    assert all(Z(X) and X*a==a*X for a in gens for X in maps)
    return maps
def compute(typ):
    G,S,T=data(typ)
    M=endo([S,T],12 if typ=='P' else 8)
    I=G**-1;hs=[I*tr(B)*G for B in M]
    E=mat([[p.trace(X*Y)/(12 if typ=='P' else 6) for Y in M]for X in hs])
    v=p.qflllgram(E,1)
    N=[sum(t*a for t,a in zip(y,M) if t) for y in v]
    B=gram(v,E);m=p.qfminim(B)
    say(typ,'gram',B,p.factor(det(B)),'min',m[1],m[0])
    units=[]
    for u in m[2]:
        U=sum(t*a for t,a in zip(u,N) if t)
        assert gram(U,G)==G and U*S==S*U and U*T==T*U
        units.append(list(map(int,u)))
    if typ=='Q':
        U=p.Mat([colflat(G*Y-tr(Y)*G) for Y in N])
        V=p.matkerint(U)
        for c in V:
            A=sum(t*a for t,a in zip(c,N) if t)
            a=p.trace(A)/12
            b=(A*A-a*A)[0,0]
            say('symmetric element',a,b,p.factor(a*a+4*b))
    mkout(IN/f'S13end{typ}.json',dict(E=ml(B),basis=list(map(ml,N)),units=units))
if __name__=='__main__':
    for typ in ['Q','P']:compute(typ)
