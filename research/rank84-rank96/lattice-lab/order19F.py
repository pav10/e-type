"""Classify the possible 19-element fixed lattices via primitive complements in E8."""
from base import *
from space13 import basis_E
from collections import Counter
from itertools import product
import numpy as np
def go():
    B=basis_E();G=tr(B)*B
    u=e(8)[0];assert q(u,G)==2
    W=p.qfminim(G,10,50000)[2]
    v=np.array(ml(W),np.int64)
    ips=(np.array(G.python(),np.int64)@v)
    a0=ips[0];idx=np.flatnonzero((((ips*v).sum(axis=0))==10)&(abs(a0)==1))
    V=v[:,idx]*a0[idx]
    say('choices',len(idx))
    reps=[];hist=Counter()
    for x in V.T:
        C=p.Mat([u,col(x.tolist())])
        K=p.matkerint(tr(C)*G)
        H=gram(K,G)
        assert det(H)==19
        i=next((i for i,h in enumerate(reps) if p.qfisom(h,H)!=0),None)
        if i is None:
            i=len(reps)
            D=p.qflllgram(H,1)
            T=gram(D,H);reps.append(T)
            F=19*T**-1;F=gram(p.qflllgram(F,1),F)
            o,g=p.qfauto(F)
            say('new',i,'Fprime',T,'root number',p.qfminim(T,2,0)[0],'F',F,'min',mv(F),'aut',o)
            mkout(IN/f'order19F-{i}.json',dict(F=ml(F),T=ml(T),order=int(o),gens=[ml(z) for z in g]))
        hist[i]+=1
    say(hist)
if __name__=='__main__':go()
