"""Recompute both Coxeter–Todd incidence tables for the pure PSL(2,8) case.

The polarization enumeration is adapted from lattice-certificates/verify_ct3.py.
Requires NumPy and cypari2. The output can be compared byte-for-byte with deep.in.
"""
import json
import sys
from pathlib import Path
from cypari2 import Pari

p=Pari()
p.allocatemem(128_000_000,silent=True)
ROOT=Path(__file__).resolve().parent
def mat(z):return p.matrix(len(z),len(z[0]),sum(z,[]))
def det(x):return p.matdet(x)
def tr(x):return p.mattranspose(x)
def is_even(x):return p.denominator(x)==1 and all(x[i,i]%2==0 for i in range(len(x)))
def gram(x,g):return tr(x)*g*x
def say(*a):print(*a, file=sys.stderr, flush=True)

from itertools import combinations
from collections import Counter
import numpy as np
def ortho(d):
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
  b=ortho(d)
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


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    certificate = json.loads((ROOT / "ctchecks.json").read_text())
    minima, generators = base_data(certificate)
    cover(certificate, minima, generators)
    binary_vectors = vec(12)
    six_vectors = vec(6)
    bit_weights = 1 << np.arange(12)
    for representative in certificate["rep"].values():
        basis = np.array(representative["R"], dtype=np.int64)
        assert p.matrank(p.Mod(mat(basis.tolist()), 2)) == 12
        indices = (binary_vectors @ basis.T % 2) @ bit_weights
        norms = minima[indices].reshape(64, 64)
        assert np.array_equal((norms // 2) % 2, (six_vectors @ six_vectors.T) % 2)
        assert (norms[0, 1:] == 8).all()
        for row in norms[1:]:
            norm_four = np.flatnonzero(row == 4)
            assert len(norm_four) == 6
            print(*norm_four)


if __name__ == "__main__":
    main()
