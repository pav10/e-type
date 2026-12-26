"""The 16 arithmetic possibilities on the augmentation part at a=2.
Every exclusion is by an explicitly checked norm, gluing map or dimension.
Use Python with numpy, cypari2 and assertions enabled.
"""
import json, sys
from collections import Counter
from itertools import combinations, product
from pathlib import Path
import numpy as np
from cypari2 import Pari

if not __debug__:
    raise RuntimeError("assertions required")
p=Pari()
p.allocatemem(256000000,silent=True)
def mat(a):return p.matrix(*a.shape,a.flatten().tolist())
def as_int(a):
    assert p.denominator(a)==1
    return np.array(a.python(),np.int64)
def tr(a):return p.mattranspose(a)

C=np.kron(np.eye(2,dtype=int),[[2,-1],[-1,2]])
F=np.eye(6,dtype=int)+1
G0=mat(np.kron(F,2*C))
Inc=np.array([[int(not (i&j).bit_count()%2) for i in range(1,8)] for j in range(1,8)])
R=Inc[:6,:6]-Inc[:6,6:]
assert np.array_equal(R.T@F@R,2*F)
assert np.array_equal(R@R,2*np.eye(6,dtype=int))
D=np.array([[1,0,1,0],[0,1,0,1]]).T

def planes():
    # Reduced column echelon bases of the totally isotropic planes in C/7C.
    for i,j in combinations(range(4),2):
        X=np.zeros((4,2),dtype=int)
        X[i,0]=X[j,1]=1
        ids=[(a,b) for a in range(4) if a not in (i,j) for b in range(2) if a>(i,j)[b]]
        for t in product(range(7),repeat=len(ids)):
            for ij,v in zip(ids,t): X[ij]=v
            if not np.any(X.T@C@X%7): yield X.copy()

def vectors(G,n,limit):
    count,_,V=p.qfminim(G,n,limit)
    assert count==2*len(V) and len(V)>0
    Z=as_int(V)
    assert np.max(np.abs(Z))<100000 and np.max(np.abs(as_int(G)))<10000
    lengths=(Z*(as_int(G)@Z)).sum(axis=0)
    assert min(lengths)>0 and max(lengths)<=n
    return Z,lengths

def order_three_images(g,s,roots):
    # Restrict to elements t with t s = s² t. Two cyclic root orbits span.
    G=mat(g)
    M=np.column_stack([roots,-roots])
    def powers(v):return np.column_stack([np.linalg.matrix_power(s,j)@v for j in range(6)])
    for v in M.T:
        B=np.column_stack([powers(M[:,0]),powers(v)])
        if p.matdet(mat(B)):break
    K=mat(B)**-1
    J=B.T@g@B
    t=s@s
    roots=np.stack([np.linalg.matrix_power(t,i)@M for i in range(6)])
    assert np.max(abs(roots))<100 and np.max(abs(B))<100 and np.max(abs(g))<100
    def matches(v):
        z=(roots*(g@M)[None,:,:]).sum(axis=1)
        return np.flatnonzero((z==v[:,None]).all(axis=0))
    ix=matches(J[0,:6]);iy=matches(J[6,6:])
    count=0
    for i in ix:
        X=roots[:,:,i].T
        result=X.T@g@M[:,iy]
        for w in iy[(result==J[:6,6,None]).all(axis=0)]:
            Y=roots[:,:,w].T
            T=mat(np.column_stack([X,Y]))*K
            if p.denominator(T)!=1:continue
            assert tr(T)*G*T==G and T*mat(s)==mat(t)*T
            count+=1
            if T**3==1:yield as_int(T)
    assert count==84

def y_data(W):
    # The Fano point basis is e_i - e_7. Add the two local gluings.
    X=np.hstack((14*np.eye(24,dtype=int),7*np.kron(R,D),2*np.kron(np.ones((6,1),dtype=int),W)))
    B=p.mathnf(mat(X))/14
    G=tr(B)*G0*B
    assert p.matdet(G)==6**12
    B=B*p.qflllgram(G,1)
    G=tr(B)*G0*B
    assert p.denominator(G)==1 and all(int(G[i,i])%2==0 for i in range(24))
    M=p.matker(p.Mod(G,2)).lift()
    assert len(M)==12
    Pair=as_int(tr(M)*G*M/2)
    U=p.mathnf(p.matconcat([2*p.matid(24),M]))
    H=tr(U)*G*U/2
    indices=[int(j)-1 for j in p.matindexrank(p.Mod(M,2))[0]]
    left=as_int(p.lift(p.Mod(mat(as_int(M)[indices]),2)**-1))
    for label,J in [('Y',G),('partial dual',H)]:
        if int(p.qfminim(J,6,0)[0]):
            _,lens=vectors(J,6,20000)
            print(label,'short witness norm',min(lens))
            return None
    Z,lens=vectors(H,8,20000)
    assert min(lens)==8
    v=left@as_int(U*mat(Z))[indices]%2
    assert np.array_equal(as_int(M)@v%2,as_int(U*mat(Z))%2)
    short=np.unique((1<<np.arange(12))@v)
    # A primitive multiplier and Frobenius, in F8 with a³=a+1.
    f=[1,2,4,3,6,7,5]
    def gen(h):
        m=np.zeros((7,7),dtype=int)
        for i,t in enumerate(f):m[f[h(i)%7]-1,t-1]=1
        g=mat(np.kron(m[:6,:6]-m[:6,6:],np.eye(4,dtype=int)))
        a=B**-1*g*B
        assert p.denominator(a)==1 and tr(a)*G*a==G
        r=left@as_int(a*M)[indices]%2
        assert np.array_equal(as_int(M)@r%2,as_int(a*M)%2)
        return r
    return short,gen(lambda i:i+1),gen(lambda i:i*2),Pair

def maps(a,b,s,t):
    eye=np.eye(12,dtype=int)
    matrices=np.vstack([(np.kron(eye,x.T)-np.kron(y,eye))%2 for x,y in [(a,s),(b,t)]])
    X=as_int(p.lift(p.matker(p.Mod(mat(matrices),2))))
    n=X.shape[1]
    assert n==8
    for col in product(range(2),repeat=n):
        Q=(X@col%2).reshape(12,12)
        assert not np.any((Q@a-s@Q)%2) and not np.any((Q@b-t@Q)%2)
        if int(p.matdet(mat(Q)))%2: yield Q

def main():
    root=Path(sys.argv[1]) if len(sys.argv)>1 else Path('/workspace/lattice-certificates')
    ct=json.loads((root/'inputs'/'seven84codes.json').read_text())
    g,s=np.array(ct['G']),np.array(ct['a'])
    assert mat(s)**7==1 and mat(s)!=1 and tr(mat(s))*mat(g)*mat(s)==mat(g)
    assert mat(g)==mat(np.array(json.loads((root/'inputs'/'ctchecks.json').read_text())['G']))
    roots,lens=vectors(mat(g),4,1000)
    assert len(lens)==378 and min(lens)==4
    Z=np.zeros(4096,dtype=bool)
    Z[(1<<np.arange(12))@(roots%2)]=True
    assert Z.sum()==378
    T=list(order_three_images(g,s,roots))
    assert len(T)==21
    print('Coxeter-Todd order-three images',len(T))
    seen=direct=0
    for i,W in enumerate(planes()):
        print('plane',i,W.T.tolist(),end=' ')
        seen+=1
        result=y_data(W)
        if result is None:
            direct+=1
            continue
        short,a,b,Pair=result
        hst=Counter()
        v=(short[None,:]>>np.arange(12)[:,None])&1
        for t in T:
            count=admissible=0
            for Q in maps(a,b,s,t):
                count+=1
                if np.any((Q.T@g@Q-Pair)%2): continue
                admissible+=1
                z=(1<<np.arange(12))@(Q@v%2)
                hst[int(Z[z].sum())]+=1
            assert count==36 and admissible==6
        print('overlap counts',dict(hst),flush=True)
        assert min(hst)>=126 and sum(hst.values())==126
    assert seen==16 and direct==10
    print('All sixteen planes excluded')

if __name__=='__main__':main()
