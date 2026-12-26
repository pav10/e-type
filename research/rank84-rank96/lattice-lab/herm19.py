"""The positive definite rank-five unimodular Hermitian genus over Q(sqrt(-19))."""
from base import *
from etype.core import neighbour
from oddflag import lines
from collections import Counter,defaultdict
from fractions import Fraction
import numpy as np
def uniq_lines(P,d,gs):
    B=np.array(list(lines(d,P)),dtype=np.int64)
    wt=P**np.arange(d)
    inv=np.array([0]+[pow(i,-1,P) for i in range(1,P)])
    codes=B@wt;x=codes.argsort()
    words=[]
    for h in gs:
        Y=B@h.T%P
        Y=Y*inv[Y[np.arange(len(Y)),(Y!=0).argmax(axis=1)]][:,None]%P
        u=x[np.searchsorted(codes[x],Y@wt)]
        assert np.array_equal(B[u],Y)
        words.append(u)
    ix=np.arange(len(B))
    while True:
        j=ix.copy()
        for w in words:ix=np.minimum(ix,ix[w])
        if np.array_equal(j,ix):break
    reps=np.flatnonzero(ix==np.arange(len(ix)))
    return B[reps]
def gen():
    K=(5,1)
    tables=[];key=defaultdict(list);mass=Fraction(0)
    def add0(G,J):
        nonlocal mass
        y=p.qfminim(G,12,30000)[2]
        t=np.array(y.python(),np.int64)
        c=tuple(np.bincount((np.array(G.python())@t*t).sum(axis=0),minlength=13))
        for m in key[c]:
            g,j,_,_=tables[m]
            if p.qfisom([G,G*J],[g,g*j])!=0:return
        key[c].append(len(tables))
        o,U=p.qfauto([G,G*J]);o=int(o);U=list(U)
        mass+=Fraction(1,o)
        assert is_structure(G,J,K) and det(G)==19**5
        say('new',len(tables),[2*int(c[q]) for q in (2,4,6,8)],o,mass)
        tables.append([G,J,o,U])
    add0(*standard(5,K));stamp=time.monotonic()
    for i,(G,J,o,U) in enumerate(tables):
        X=p.matker(p.Mod(J,5));assert len(X)==5
        gs=[np.array(ml(p.lift(p.matinverseimage(X,w*X))),np.int64) for w in U]
        reps=uniq_lines(5,5,gs)
        for t in reps:
            u=p.lift(X*col(t.tolist()))
            result=neighbour(G,J,K,p.Mat(u),(5,0))
            assert result is not None
            add0(*result)
        say(i,len(reps),len(tables),float(mass),round(time.monotonic()-stamp,1))
        mkout(IN/'herm19.json',[dict(G=ml(g),J=ml(j),order=o,gens=list(map(ml,u))) for g,j,o,u in tables])
    say('total mass',mass,len(tables))
if __name__=='__main__':gen()
