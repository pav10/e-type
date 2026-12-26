from ctframe import *
import numpy as np
from collections import Counter
from itertools import combinations
def bits(A):
    return np.array([int(x)%2 for x in A],np.int64)@(1<<np.arange(len(A)))
def classify():
 G,B,D=hexa()
 t=p.qfminim(G,8,100000)
 print('counts',p.qfrep(G,8,1))
 X=np.array(t[2].python(),np.int64)
 q=(X*(np.array(G.python(),np.int64)@X)).sum(axis=0)
 num=(1<<np.arange(12))@(X%2)
 dist=np.full(4096,15);dist[0]=0
 np.minimum.at(dist,num,q)
 print(Counter(dist))
 V=np.flatnonzero(dist==8)
 print('coincident',np.unique(num[q==4]).size)
 G0=np.array(G.python(),np.int64)
 N=np.arange(4096)
 B=(N[:,None]>>np.arange(12))&1
 M=B@G0
 F1=np.array((M@B.T)%2,np.int8)
 print('neighbors',len(V),np.unique((F1[V][:,V]==0).sum(axis=1),return_counts=True))
 mkout(IN/'CTcosets.json',dict(dist=dist.tolist(),G=G.python()))
if __name__=='__main__':classify()
def ortho(d,g):
  # hyperbolic basis over F2 (singular vectors of the norm quadratic form)
  z=np.arange(4096)
  W=z[(d%4==0)&(z!=0)]
  basis1=[];basis2=[]
  for _ in range(6):
    a=int(W[0]);b=int(W[d[W^a]==6][0])
    basis1.append(a);basis2.append(b)
    W=W[(d[W^a]%4==0)&(d[W^b]%4==0)]
  return basis1+basis2
def subs(n,k):
    for I in combinations(range(n),k):
        Y=np.eye(n,dtype=np.int64)[:,list(I)]
        J=[i for i in range(n) if i not in I]
        places=[(i,j) for j,d in enumerate(I) for i in J if i>d]
        T=1<<len(places)
        for x in range(T):
            B=Y.copy()
            for u,ij in enumerate(places):B[ij]=(x>>u)&1
            K=np.eye(n,dtype=np.int64)[:,J]
            K[list(I),:]=B[J].T
            yield B,Y,K
def numbers(B):return ((np.array(B)[None,:]>>np.arange(12)[:,None])&1)
def vec(n):return ((np.arange(1<<n)[:,None]>>np.arange(n))&1)
def all_deep():
  a=read(IN/'CTcosets.json');G=np.array(a['G']);d=np.array(a['dist'])
  b=ortho(d,G)
  print('hyper',b)
  H=np.array(b,dtype=np.int64)
  t=vec(6);D=[]
  tot=0;hist=Counter()
  for k in range(7):
    pairs=list(combinations(range(k),2))
    tt=1<<len(pairs)
    M=np.zeros((tt,k,k),np.int64)
    for j,(i,z) in enumerate(pairs):M[:,i,z]=M[:,z,i]=(np.arange(tt)>>j)%2
    for B,Y,K in subs(6,k):
        A=np.zeros((tt,12,6),np.int64)
        A[:,:6,:k]=B
        A[:,6:,:k]=Y@M
        A[:,6:,k:]=K
        X=(t@A.transpose(0,2,1)%2)@H
        # input columns H may overlap, so sum the basis vectors in binary
        cols=(numbers(b)@A%2).transpose(0,2,1)
        X=(t@cols%2)@(1<<np.arange(12))
        Z=d[X];assert not np.any(Z%4)
        J=(Z==4).sum(axis=1)
        hist.update(J.tolist())
        D+=X[J==0].tolist()
        tot+=tt
  print(tot,hist,'deep',len(D))
  mkout(IN/'CTdeep.json',D)
  types=Counter()
  for c in D:
    c=np.array(c);m=0
    W=np.ones(4096,bool)
    for i in range(4096):
        if W[i]:
            W[c^i]=False
            m+=int((d[c^i]==4).sum()==6)
    types[m]+=1
  print(types)
def rankx(L):
    b={}
    for x in L:
        v=int(x)
        while v:
            if v.bit_length() not in b:
                b[v.bit_length()]=v;break
            v^=b[v.bit_length()]
    return len(b)
def study(k=0):
    d=np.array(read(IN/'CTcosets.json')['dist'])
    c=np.array(read(IN/'CTdeep.json')[k]);W=np.ones(4096,bool);C=Counter()
    for i in range(4096):
        if not W[i]:continue
        x=c^i;W[x]=False
        if not i:continue
        y=np.flatnonzero(d[x]==4)
        z=y[:,None]^y[None]
        w=y[:,None,None]^z[None]
        C[rankx(y^y[0]),len(set(z.ravel())),len(set(w.ravel()))]+=1
    print(k,C)
