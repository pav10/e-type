"""Recover the maximal totally singular spaces from exterior coordinates."""
from base import *
import numpy as np
from itertools import product,permutations,combinations
from collections import Counter
from functools import lru_cache
from etype.core import _kron
def basis_E():
    I=e(8);h=col([1]*8)/2
    B=p.Mat([h]+[I[j]-I[j+1] for j in range(1,7)]+[I[6]+I[7]])
    assert abs(p.matdet(B))==1 and is_even(tr(B)*B)
    return B
def spaces():
    for row in (LOG/'polar13.log').read_text().strip().splitlines():
        code,j,order,*z=row.split()
        yield code,int(j),int(order),list(map(int,z))
def decode(code,s):
    masks=[[x for x in range(16) if x.bit_count()%2==d] for d in [0,1]]
    G=p.matrix(8,8)
    for k in range(8):
        for j,m in enumerate(masks[0]):
            for i in range(4):
                if k%4!=i:continue
                val=(1 if k<4 else (-5 if m>>i&1 else 5))
                if (m&((1<<i)-1)).bit_count()%2:val=-val
                G[masks[1].index(m^(1<<i)),k]+=s[j]*val
    B=basis_E() if code=='E8' else e(8)
    H=tr(B)*B
    U=p.matker(p.Mod(G*B,13))
    assert len(U)==4 and gram(U,H)==0
    return H,p.lift(U),B
def gen(code):
    I=e(8);R=[I[i]-I[i+1] for i in range(7)]
    if code=='I8':R+=[I[0]]
    else:R+=[I[0]+I[1],col([1]*8)/2]
    return [p.Mod(I-2*v*tr(v)/(tr(v)*v),13) for v in R]
def submatrices(code,j,B,U):
    words=[a.split()[1] for a in (IN/(code+'-stab.txt')).read_text().splitlines() if int(a.split()[0])==j]
    A=gen(code);V=p.Mod(B*U,13)
    z=[]
    for word in words:
        H=V
        for i in word:H=A[int(i)]*H
        T=p.matinverseimage(V,H)
        assert V*T==H
        z.append(ml(p.lift(T)))
    assert len(words)==100
    return z
@lru_cache(maxsize=None)
def sp(d):
    if d==0:return np.zeros((1,4,0),np.int64)
    a=[]
    for ids in combinations(range(4),d):
        loc=[(i,j) for j,y in enumerate(ids) for i in range(y+1,4) if i not in ids]
        U=np.zeros((13**len(loc),4,d),np.int64)
        for j,y in enumerate(ids):U[:,y,j]=1
        for k,(i,j) in enumerate(loc):U[:,i,j]=np.arange(len(U))//13**k%13
        a.append(U)
    return np.concatenate(a)
@lru_cache(maxsize=None)
def basis_wedge(d):return list(combinations(range(4),d))
def wedge(A,d):
    w=basis_wedge(d)
    # A: (...,4,d) or (...,4,4)
    q=list(combinations(range(A.shape[-1]),d))
    C=np.zeros(A.shape[:-2]+(len(w),len(q)),dtype=np.int64)
    for k,ip in enumerate(w):
        for l,iq in enumerate(q):
            for a in permutations(iq):
                parity=sum(i>j for v,i in enumerate(a) for j in a[v+1:])%2
                u=1-2*parity
                for i,j in zip(ip,a):u=u*A[...,i,j]
                C[...,k,l]+=u
    return C%13
inv=np.array([0]+[pow(j,-1,13) for j in range(1,13)])
def codes(Y):
    return ((Y*inv[Y[np.arange(len(Y)),(Y!=0).argmax(axis=1)]][:,None])%13)@(13**np.arange(Y.shape[1]))
def smallgens(gens):
    gs=[np.eye(4,dtype=np.int64)]
    seen={gs[0].tobytes()};keep=[]
    for g in np.asarray(gens,np.int64):
        if g.tobytes() in seen:continue
        keep.append(g)
        for t in gs:
            for a in keep:
                x=t@a%13;y=x.tobytes()
                if y not in seen:seen.add(y);gs.append(x)
    return keep,len(gs)
def orbits(d,gens):
    N=len(sp(d))
    if d in [0,4]:return [0],np.zeros(1,np.int32)
    X=wedge(sp(d),d)[...,0]
    a=codes(X);ix=a.argsort();sort=a[ix]
    assert np.all(np.diff(sort)>0)
    T=wedge(np.asarray(gens,dtype=np.int64),d)
    perms=[ix[np.searchsorted(sort,codes(X@t.T%13))] for t in T]
    t=np.arange(N)
    while True:
        prev=t.copy()
        for p0 in perms:t=np.minimum(t,t[p0])
        if np.array_equal(prev,t):break
    r=np.flatnonzero(t==np.arange(N))
    assert len(np.unique(t))==len(r)
    return r,t
def gen_stab():
    out=[]
    for code,j,m,s in spaces():
        H,U,B=decode(code,s)
        system=submatrices(code,j,B,U)
        keep,order=smallgens(system)
        target=(696729600 if code=='E8' else 10321920)//m
        orbs=[orbits(d,keep)[0] for d in range(5)]
        dense=math.prod(map(len,[orbs[1],orbs[2]]))
        say(code,j,len(keep),order,'of',target,list(map(len,orbs)))
        out.append(dict(code=code,j=j,G=ml(H),U=ml(U),gens=[x.tolist() for x in keep],order=order,classes=[list(map(int,x)) for x in orbs]))
        mkout(IN/'sub13.json',out)
if __name__=='__main__':gen_stab()
