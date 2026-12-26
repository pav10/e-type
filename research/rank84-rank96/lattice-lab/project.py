"""Multiplicity-one rational constituents of finite permutation groups."""
from base import *
def from_perm(name):
    v,ps=read(IN/(name+'perm.json'))
    n=len(v)
    gs=[p.Mat([e(n)[i-1] for i in y]) for y in ps]
    Q={0:col(v)}
    todo=[0]
    for j in todo:
        for x,y in zip(gs,ps):
            k=y[j]-1
            z=x*Q[j]
            if k in Q:assert z==Q[k]
            else:Q[k]=z;todo.append(k)
    P=p.Mat([Q[i] for i in range(n)])
    assert P==tr(P) and P*P==P*p.trace(P)/p.matrank(P)
    say("projector",n,p.matrank(P));W=p.mathnf(P,4)[0];say("hnf",len(W))
    S=p.matkerint(e(n)*int(p.trace(P)/p.matrank(P))-P);say("saturated",len(S))
    out=[]
    for tag,B in zip(['proj','sat'],(W,S)):
        B=B*p.qflll(B,1);say("LLL dims",B.matsize());G=tr(B)*B
        G/=p.content(G)
        R=p.qflllgram(G,1)
        B*=R;G=gram(R,G)
        h=[p.matinverseimage(B,a*B) for a in gs]
        assert all(Z(a) and gram(a,G)==G for a in h)
        vv=list(map(int,p.matsnf(G)))
        from collections import Counter
        say(name,tag,len(G),min(int(G[k,k]) for k in range(len(G))),Counter(vv),p.factor(p.matdet(G)))
        data=dict(G=ml(G),gen=list(map(ml,h)),tag=tag)
        mkout(IN/(name+tag+'.json'),data)
        out.append(data)
    return out
if __name__=='__main__':
    for arg in sys.argv[1:]:from_perm(arg)
