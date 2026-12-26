# Verify all Coxeter-Todd polarizations and all cyclic gluings of three blocks.
from base import *
from itertools import combinations
from collections import Counter
from functools import lru_cache
from tempfile import TemporaryDirectory
from subprocess import run
import numpy as np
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

def base_data(f):
    G=mat(f['G'])
    assert det(G)==3**6 and tr(G)==G and is_even(G)
    assert p.qfsign(G)==[12,0] and is_even(3*G**-1)
    assert p.qfminim(3*G**-1,3,1)[0]==0
    assert p.qfminim(3*G**-1,4,1)[0]==p.qfminim(G,4,1)[0]==756
    u,_,W=p.qfminim(G,9,30000)
    assert u==2*len(W)
    X=np.array(W.python(),np.int64)
    B=np.array(G.python(),np.int64)
    norms=(X*(B@X)).sum(axis=0)
    assert min(norms)==4 and max(norms)==8
    d=np.full(4096,99);d[0]=0
    np.minimum.at(d,(1<<np.arange(12))@(X%2),norms)
    assert Counter(d.tolist())=={0:1,4:378,6:2016,8:1701}
    gens=[]
    for g in f['aut']:
        assert gram(mat(g),G)==G
        P=(vec(12)@np.array(g).T%2)@(1<<np.arange(12))
        assert np.array_equal(d[P],d)
        gens.append(P)
    return d,gens
def all_deep(d):
  b=ortho(d,None)
  assert p.matrank(p.Mod(mat(numbers(b).tolist()),2))==12
  W=vec(12)
  assert np.array_equal((d[(W@numbers(b).T%2)@(1<<np.arange(12))]//2)%2,(W[:,:6]*W[:,6:]).sum(axis=1)%2)
  t=vec(6);D=[];tot=0;hist=Counter()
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
        cols=(numbers(b)@A%2).transpose(0,2,1)
        X=(t@cols%2)@(1<<np.arange(12))
        Z=d[X];assert not np.any(Z%4)
        J=(Z==4).sum(axis=1)
        hist.update(J.tolist())
        D+=X[J==0].tolist()
        tot+=tt

  assert tot==151470 and len(D)==1944
  return {tuple(sorted(x)) for x in D}
def cover(f,d,gens):
    missing=all_deep(d)
    counts=[]
    for row in f['rep'].values():
        R=np.array(row['R'])
        W=vec(6)@R[:,:6].T%2
        start=tuple(sorted(W@(1<<np.arange(12))))
        assert start in missing
        todo=[start];missing.remove(start)
        for y in todo:
            for g in gens:
                z=tuple(sorted(g[list(y)]))
                if z in missing:missing.remove(z);todo.append(z)
        counts.append(len(todo))
    assert counts==[324,1620] and not missing
    say("maximal singular subspaces 151470, deep orbits",counts)
V6=vec(6);B=np.eye(6,dtype=np.int64);I2=1<<np.arange(6)
triu=np.triu_indices(6,1)
pairs=np.zeros((15,6,6),np.int64)
pairs[np.arange(15),triu[0],triu[1]]=1;pairs+=pairs.transpose(0,2,1)
@lru_cache(None)
def bit(n):return vec(n)
def allS(g,gsq):
    q=(pairs+g@pairs@g.T+gsq@pairs@gsq.T)%2
    bs=q[:,triu[0],triu[1]]@(1<<np.arange(15))
    pos={};ids=[]
    for j,u in enumerate(bs):
        u=int(u)
        while u:
            i=u.bit_length()
            if i in pos:u^=pos[i]
            else:pos[i]=u;ids.append(j);break
    return q[ids]
def solve(X,g):
    g2=g@g%2;assert np.array_equal(g2@g%2,B)
    ac=(V6@g.T%2)@I2;bc=ac[ac];p1=(V6@g2%2)@I2;p2=p1[p1]
    h=allS(g,g2)
    d0=np.arange(1,64)
    d=d0[(d0<=p1[d0])&(d0<=p2[d0])]
    v=X[d]
    y=bc[X[p1[d]]];z=ac[X[p2[d]]]
    A=(v[:,:,None,None]^y[:,None,:,None]^z[:,None,None,:]).reshape(len(d),-1)
    ok=np.ones((len(d),64),bool)
    ok[np.arange(len(d))[:,None],A]=False
    ix=np.argsort(ok.sum(axis=1))
    j=ix[0]
    if ok[j].sum()<=32:
        # Every S d lies in the hyperplane perpendicular to d.
        assert not ok[j,(V6@V6[d[j]])%2==0].any()
        return len(h),[]
    C=bit(len(h))
    for j in ix:
        T=(C@(h@V6[d[j]])%2)@I2
        C=C[ok[j,T]]
        if not len(C):return len(h),[]
    return len(h),((C@h.reshape(len(h),36))%2).reshape(-1,6,6).tolist()

def check_case(row,d,exe):
    V=vec(12);Q=1<<np.arange(12)
    R=np.array(row['R'],np.int64)
    assert p.matrank(p.Mod(mat(R.tolist()),2))==12
    L=(V@R.T%2)@Q;Z=d[L].reshape(64,64)
    assert np.array_equal((Z//2)%2,(V6@V6.T)%2)
    assert all(int(w)==8 for w in Z[0,1:])
    X=np.array([[0]*6]+[np.flatnonzero(w==4).tolist() for w in Z[1:]])
    assert X.shape==(64,6)
    gens=[]
    for lift in row['lift']:
        A=V[np.array(lift)].T
        P=(V@A.T%2)@Q
        assert len(set(P))==4096 and np.array_equal(d[P],d)
        G=L.argsort()[P[L[I2]]]
        assert max(G)<64
        gens.append((V6[G].T@I2).tolist())
    t=str(len(gens))+'\n'+'\n'.join(' '.join(map(str,g)) for g in gens)+'\n'
    o=run([exe],input=t,text=True,capture_output=True,check=True).stdout.splitlines()
    assert o[-2:]==['covered 19109889','DONE']
    hist=Counter()
    for line in o[:-2]:
        g=V6[json.loads(line[2:])]
        z,S=solve(X,g)
        assert not S
        hist[z]+=1
    say('cyclic glue representatives',sum(hist.values()),'by invariant dimension',hist)
    return len(o)-2
def main():
    assert __debug__
    f=read(IN/'ctchecks.json')
    d,gens=base_data(f)
    cover(f,d,gens)
    with TemporaryDirectory() as tmp:
        exe=Path(tmp)/'conjugates'
        run(['g++','-O3','-std=c++17',root/'ctconjugates.cpp','-o',exe],check=True)
        assert [check_case(row,d,exe) for row in f['rep'].values()]==[194,1728]
if __name__=='__main__':main()
