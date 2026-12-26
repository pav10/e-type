"""Integral intertwining maps from the Leech lattice to symmetric P48n gluings."""
from base import *
def colflat(A):return p('A->Col(concat(apply(Vec,Vec(A))))')(A)
def reshape(v,n):return p('(v,n)->matrix(n,#v/n,i,j,v[(j-1)*n+i])')(v,n)
def intertwiners(gens,target):
    n=len(gens[0]);m=len(target[0]);r=0
    # source irreducible over Q, so it suffices to choose the image of the first vector.
    C=[e(n)[0]];W=[e(m)]
    for x,y in zip(C,W):
        for a,b in zip(gens,target):
            if len(C)==n:break
            if p.matrank(p.Mat(C+[a*x]))==len(C)+1:
                C.append(a*x);W.append(b*y)
    assert len(C)==n
    B=p.Mat(C)**-1
    images=e(m)
    for a,b in zip(gens,target):
        A=B*a*p.Mat(C)
        for j,op in enumerate(W):
            E=b*op-sum(z*w for z,w in zip(A[j],W))
            z=E*images
            if z==0:continue
            images*=p.matker(z)
    say('rational dimension',len(images))
    def recover(y):return p.Mat([op*y for op in W])*B
    S=p.matrixqz(p.Mat([colflat(recover(y)) for y in images]),-2)
    maps=[reshape(y,m) for y in S]
    assert all(X*a==b*X for a,b in zip(gens,target) for X in maps)
    return maps
def homform(F,H,Xs):
    E=F**-1
    r=len(Xs)
    def ip(X,Y):
        P=E*tr(X)*H*Y
        assert P+E*tr(Y)*H*X==(P[0,0]+(E*tr(Y)*H*X)[0,0])*e(len(F))
        return 2*p.trace(P)/len(F)
    return mat([[ip(X,Y) for Y in Xs] for X in Xs])
def get_hom():
    data=read(IN/'P48.json');F=mat(data['Leech']);H=mat(data['G'])
    Xs=intertwiners(list(map(mat,data['A'])),list(map(mat,data['gensH'])))
    P=homform(F,H,Xs)
    L=p.qflllgram(P,1);Xs=[sum(x*c for x,c in zip(Xs,v)) for v in L]
    P=gram(L,P)
    say('P',P,'det',det(P),'min',mv(P))
    mkout(IN/'hom.json',dict(X=[ml(x) for x in Xs],P=ml(P)))
def hom_cases():
    dat=read(IN/'hom.json');P=mat(dat['P']);Xs=list(map(mat,dat['X']))
    a=read(IN/'glue-H.json');leech=mat(read(IN/'P48.json')['Leech'])
    y0=p.qfminim(leech,4,1,2)[2][0];assert q(y0,leech)==4
    C=p.Mat([colflat(x) for x in Xs])
    Id=e(len(P))
    def lgt(v):return sum(x*c for x,c in zip(Xs,v))
    for i,z in enumerate(a):
        f=mat(z['f']);path=OUT/'glue'/f'H-{i}.json'
        T=p.Mat([colflat(f*x) for x in Xs])
        A=p.lift(p.matinverseimage(p.Mod(C,2),p.Mod(T,2)))
        assert p.Mod(C*A-T,2)==0
        V=p('(t,i)->matconcat([i,0*i;t,2*i])')(A,Id)
        Q=gram(V,dsum(P,P))/2
        r,S,W=p.qfminim(Q,None,1,2)
        S=q(W[0],Q)
        say(i,int(S),int(r),p.matdet(Q))
        val=read(path)
        if S>4 or val['norm']<=8:continue
        v=V*W[0]
        x=lgt(v[:len(P)])*y0;y=lgt(v[len(P):])*y0
        u=col(list(x)+list((y-f*x)/2))
        assert Z(u) and q(u,mat(val['G']))==2*S
        val.update(norm=2*int(S),vector=list(map(int,u)),method='Hom(Leech)')
        mkout(path,val)
if __name__=='__main__':
    if not (IN/'hom.json').exists():get_hom()
    hom_cases()
