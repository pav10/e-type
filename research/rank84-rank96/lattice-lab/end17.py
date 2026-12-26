"""Integral commutant of the SL(2,17) action."""
from sl17_local import *
from hom import colflat,reshape
def endo(gens):
    n=len(gens[0]);C=[e(n)[0]];W=[e(n)]
    for x,y in zip(C,W):
        for a in gens:
            if len(C)==n:break
            if p.matrank(p.Mat(C+[a*x]))==len(C)+1:
                C.append(a*x);W.append(a*y)
    assert len(C)==n
    B=p.Mat(C)**-1
    say('cyclic orbit',len(W),'den',p.denominator(B))
    images=e(n)
    for a in gens:
        A=B*a*p.Mat(C)
        for j,op in enumerate(W):
            if len(images)==12:break
            E=a*op-sum(z*w for z,w in zip(A[j],W) if z)
            z=E*images
            if z==0:continue
            images*=p.matker(z)
    say('rational dimension',len(images))
    def recover(y):return p.Mat([op*y for op in W])*B
    U=p.Mat([colflat(recover(y)) for y in images])
    w=p.denominator(U)
    R=tr(U*w);L=p.matrix(12,0)
    for j in range(0,len(R),100):
        L=p.mathnf(p.matconcat([L,p.Mat(list(R[j:j+100]))]),4)[0]
    say("integral basis")
    S=(U*w)*tr(L)**-1
    maps=[reshape(y,n) for y in S]
    assert all(Z(X) and X*a==a*X for a in gens for X in maps)
    return maps
def main():
    G,S,T,r=data()
    M=endo([S,T]);I=G**-1
    say('commutant obtained')
    hs=[I*tr(B)*G for B in M]
    matdot=p('(A,B)->sum(i=1,#B,A[i,]*B[,i])')
    E=mat([[matdot(X,Y)/16 for Y in M] for X in hs])
    v=p.qflllgram(E,1)
    N=[sum(t*a for t,a in zip(y,M) if t) for y in v]
    B=gram(v,E);m=p.qfminim(B)
    say('gram',p.factor(det(B)),'min',m[1],m[0])
    units=[]
    for u in m[2]:
        U=sum(t*a for t,a in zip(u,N) if t)
        assert gram(U,G)==G and U*S==S*U and U*T==T*U
        units.append(list(map(int,u)))
    mkout(IN/'end17.json',dict(E=ml(B),basis=list(map(ml,N)),units=units))
if __name__=='__main__':main()
