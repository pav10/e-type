from hom import *
from collections import Counter
def latticeH(i):
    j=read(IN/'P48.json')
    hh=mat(j['Leech'])
    dat=read(IN/'hom.json');P=mat(dat['P']);Xs=list(map(mat,dat['X']))
    f=mat(read(IN/'glue-H.json')[i]['f'])
    z=read(OUT/'glue'/f'H-{i}.json')
    G=mat(z['G'])
    C=p.Mat([colflat(x) for x in Xs])
    T=p.Mat([colflat(f*x) for x in Xs])
    A=p.lift(p.matinverseimage(p.Mod(C,2),p.Mod(T,2)))
    V=p('(t,i)->matconcat([i,0*i;t,2*i])')(A,e(8))
    Q=gram(V,dsum(P,P))/2
    L=p.qflllgram(Q,1);Q=gram(L,Q);V*=L
    W=[]
    for c in V:
        x=sum(b*y for b,y in zip(c[:8],Xs) if b) if any(c[:8]) else p.matrix(48,24)
        y=sum(b*y for b,y in zip(c[8:],Xs) if b) if any(c[8:]) else p.matrix(48,24)
        W.append(p('(X,Y)->matconcat([X;Y])')(x,(y-f*x)/2))
    assert all(Z(x) for x in W)
    assert all(gram(w,G)*2==Q[k,k]*hh for k,w in enumerate(W))
    assert 2*gram(sum(W),G)==sum(sum(v) for v in Q)*hh
    return Q,G,W
def endH():
    fo=IN/'Hend.json'
    if fo.exists():return list(map(mat,read(fo)))
    j=read(IN/'P48.json')
    g=list(map(mat,j['A']))
    B=intertwiners(g,g)
    G=mat(j['Leech'])
    H=homform(G,G,B)
    T=p.qflllgram(H,1)
    say('End',gram(T,H))
    D=[sum(a*b for a,b in zip(v,B)) for v in T]
    mkout(fo,list(map(ml,D)))
    return D
def rankgroup(i):
    Q,G,W=latticeH(i);D=endH()
    Y=p.Mat([colflat(Wi) for Wi in W])
    def right(d):
        Z1=p.Mat([colflat(w*d) for w in W])
        h=p.matinverseimage(Y,Z1)
        assert Z(h) and Y*h==Z1
        return h
    R=list(map(right,D))
    say('central module',p.qfminim(Q,8,0)[0],[h[0,0] for h in R])
    order,gg=p.qfauto([Q]+[Q*r for r in R])
    say('symmetry',order,len(gg))
    B=p.matconcat(W);out=[]
    piv=[int(x)-1 for x in p.matindexrank(B)[1]]
    assert len(piv)==96
    h=p.Mat([B[i] for i in piv])**-1
    for y in gg:
        assert gram(y,Q)==Q and all(y*r==r*y for r in R)
        C=p.matconcat([sum(w*b for w,b in zip(W,c) if b) for c in y])
        a=p.Mat([C[i] for i in piv])*h
        say('gen',p.trace(a),Z(a),p.denominator(a))
        assert a*B==C and gram(a,G)==G
        if Z(a):out.append(ml(a))
    mkout(IN/f'Haction{i}.json',out)
if __name__=='__main__':rankgroup(23)
