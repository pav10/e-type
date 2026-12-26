"""A 2-primary discriminant module of the rational U3(3).2 representation."""
from base import *
def primbasis(C,r):
    return p.Mat([C[int(i)-1] for i in p.matindexrank(C)[1]][:r])
def check(name):
    u=read(IN/(name+'.json'));G=mat(u['G']);A=list(map(mat,u['gen']))
    assert all(gram(g,G)==G for g in A)
    assert p.denominator(G**-1)==12
    m=p.Mod(G,2)
    R=p.matker(m)
    T=p.Mod(12*G**-1,2)
    S=primbasis(T,8)
    Y=primbasis(p.matconcat([S,R]),14)
    assert len(Y)==len(R)==14 and p.matrank(T)==8 and m*S==0
    C=p.lift(Y)
    E=p.Mod(gram(C,G)/2,2)
    assert p.matrank(E)==6 and E*S0()==0
    Q=p.Mat([col(v[8:]) for v in E[8:]])
    say('Q',p.lift(Q))
    small=[]
    for g in A:
        b=p.matinverseimage(Y,g*Y)
        c=p.Mat([col(v[8:]) for v in b[8:]])
        assert b*S0()==S0()*p.Mat([col(v[:8]) for v in b[:8]])
        assert gram(c,Q)==Q
        small.append(c)
    def flat(x):return p('M->Col(concat(apply(Vec,Vec(M))))')(x)
    L=[p.Mod(e(6),2)]
    for j in L:
        for g in small:
            w=j*g
            if p.matrank(p.Mat([flat(x) for x in L+[w]]))>len(L):L.append(w)
    say('matrix algebra dimension',len(L))
    assert len(L)==36
    mkout(PR/'unitary6.json',dict(Y=ml(C),U=[ml(p.lift(c)) for c in small],Q=ml(p.lift(Q))))
def S0():return p.Mat(list(e(14))[:8])
if __name__=='__main__':check('u3sat')
