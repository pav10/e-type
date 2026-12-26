from q17 import *
import numpy as np
from functools import lru_cache
from collections import Counter
P=17
F=P*P;VR=np.arange(F)
u=VR%P;v=VR//P
norm=(u*u-u*v+v*v)%P
bar=(u-v)%P+P*((-v)%P)
mul=((u[:,None]*u-v[:,None]*v)%P+P*((u[:,None]*v+v[:,None]*(u-v))%P))
inv=np.array([0]+[int(np.flatnonzero(x==1)[0])for x in mul[1:]])
add=(u[:,None]+u)%P+P*((v[:,None]+v)%P)
def norm_line(X):
    a=np.argmax(X>0,axis=1)
    h=X[np.arange(len(X)),a]
    assert np.all(h>0)
    return mul[inv[h,None],X]
def encode(X):return X@np.array([F*F,F,1])
def tovec(X):return X%17+(X//17)*0
def mm(A,B):
    a,b=A%P,A//P
    c,d=B%P,B//P
    return (a@c-b@d)%P+P*((a@d+b@(c-d))%P)
def lines():
    a,b=np.where((1+norm[:,None]+norm)%17==0)
    c=np.flatnonzero(norm==16)
    return np.vstack([np.column_stack([np.zeros(len(c),np.int64),np.ones(len(c),np.int64),c]),np.column_stack([np.ones(len(a),np.int64),a,b])])
L=lines()
assert L.shape==(4914,3)
lab=encode(L)
assert (np.diff(lab)>0).all()
def matrix(U):
    y=p.lift(p.Mod(U,P))
    x=np.array(y.python(),np.int64)
    return ((x[::4]+6*x[3::4])%17+17*((x[1::4]-6*x[3::4])%17))
def images(P,T):
    S=matrix(P*T*P**-1)[:,::4]
    assert np.array_equal(mm(bar[S.T],S),np.eye(3,dtype=np.int64))
    ix=np.searchsorted(lab,encode(norm_line(mm(L,S.T))))
    assert np.array_equal(np.sort(ix),np.arange(len(L)))
    return ix
@lru_cache(None)
def info():return read(IN/'q17classes.json')
def suborbs(V):
    points=np.ones(len(L),bool);Z=[]
    for j in range(len(points)):
        if not points[j]:continue
        points[j]=False;s=[j]
        for i in s:
            for b in V:
                j0=b[i]
                if points[j0]:s.append(j0);points[j0]=False
        Z.append((j,len(s)))
    return np.array(Z,np.int64)
def orbits(i):
    f=info()[i];G=mat(f['G']);P=mat(f['P'])/f['den']
    V=suborbs([images(P,mat(t)) for t in f['aut']]);W=L[V[:,0]]
    n,_,R=p.qfminim(G,4,200)
    assert 2*len(R)==n
    a=matrix(P*R) if n else np.zeros((3,0),np.int64)
    q=mm(bar[W],a)
    low=np.flatnonzero((q!=0).all(axis=1))
    return V,low
def allorb():
    states=[];tot=0;lowtot=0
    for i in range(70):
        V,low=orbits(i)
        say(i,info()[i]['order'],len(V),len(low))
        states.append([V.tolist(),low.tolist()])
        tot+=len(V);lowtot+=len(low)
    say('total',tot,'without norm 1/2 simple',lowtot)
    mkout(IN/'q17flags.json',states)
if __name__=='__main__':allorb()
