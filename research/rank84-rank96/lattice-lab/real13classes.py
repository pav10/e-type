from real13 import *
def invariant(G,V,short=2):
    a,_,R=p.qfminim(G,short,1000)
    assert len(R)==int(a)//2
    g=np.array(G.python(),np.int64);v=np.array(V.python(),np.int64)
    B=np.array(R.python(),np.int64);Z=B.T@g@v@B
    d=Z.diagonal()
    b=(B.T@g@B)**2
    u=tuple(sorted(Counter(zip(d.tolist(),(b@(d==0)).tolist(),((Z*Z)@(d==0)).tolist())).items()))
    return u
def canon(v):
    x=tuple(int(i)%3 for i in v);return min(x,tuple((-u)%3 for u in x))
def orbits(G,V,H,sgn):
    t=np.array
    R=lines(G,V,sgn);A=[np.array(x.python(),np.int64) for x in H];ret=[]
    while R:
        x=min(R);todo=[x];R.remove(x)
        for y in todo:
            w=np.array(y)
            for a in A:
                z=canon(a@w)
                if z in R:todo.append(z);R.remove(z)
        ret.append((x,len(todo)))
    return ret
def search():
    target=Fr(28142383,9057484800);mass=Fr();seen={};states=[]
    def add(A,B):
        nonlocal mass
        key=invariant(A,B)
        if key in seen:return
        u,h=autos(A,B);mass+=Fr(1,u)
        say('new',len(states),'key',key,'mass',mass,'fraction',float(mass/target),'rem',target-mass)
        seen[key]=len(states)
        states.append(dict(G=ml(A),V=ml(B),aut=[ml(g) for g in h],order=u))
        mkout(IN/'real13even.json',states)
    add(*start())
    for i,r in enumerate(states):
        G,V=mat(r['G']),mat(r['V']);H=[mat(h) for h in r['aut']]
        for sgn in [1,-1]:
            dec=orbits(G,V,H,sgn);say('orbits',i,sgn,len(dec))
            for v,n in dec:
                A,B=three_nb(G,V,col(v));add(A,B)
                if mass==target:return
if __name__=='__main__':search()
