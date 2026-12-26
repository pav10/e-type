"""Recount the 13:12 polar spaces and check every short vector by its moments.

This file uses NumPy and a C++17 compiler. It reads no lattice-reduction output.
"""
from pathlib import Path
from itertools import combinations,permutations
from collections import Counter
from functools import lru_cache
import subprocess,tempfile,math,json
import numpy as np
root=Path(__file__).resolve().parent
data=root/'proofs'/'stab13'
def get(name):return json.loads((data/(name+'.json')).read_text())
p=13
eye=np.eye(8,dtype=np.int64)
inv=np.array([0]+[pow(i,-1,13) for i in range(1,13)])
def rat_mod(a,d):return a*int(inv[d])%13
def left_inverse(U):
    A=np.column_stack((U,eye[:len(U),:len(U)]))%13
    n=len(U);m=U.shape[1]
    for i in range(m):
        r=next(j for j in range(i,n) if A[j,i])
        A[[i,r]]=A[[r,i]]
        A[i]=A[i]*inv[A[i,i]]%13
        for j in range(n):
            if j!=i:A[j]=(A[j]-A[j,i]*A[i])%13
    L=A[:m,m:]
    assert np.array_equal(L@U%13,np.eye(m))
    return L
def polar():
    # Rebuild the two reflection actions in temporary storage.
    with tempfile.TemporaryDirectory() as name:
        loc=Path(name);(loc/'inputs').mkdir()
        exe=loc/'enumerate'
        subprocess.run(['g++','-std=c++17','-O3',str(root/'polar13.cpp'),'-o',str(exe)],check=True)
        out=subprocess.run([str(exe)],cwd=loc,check=True,stdout=subprocess.PIPE,text=True).stdout
        words={}
        for c in ('E8','I8'):
            for line in (loc/'inputs'/(c+'-stab.txt')).read_text().splitlines():
                j,w=line.split()
                words.setdefault((c,int(j)),[]).append(w)
        for line in out.splitlines():
            code,j,count,*s=line.split();j=int(j)
            yield code,j,int(count),np.array(s,np.int64),words[(code,j)]
def polar_data(code,s,obj):
    # Twice the basis matrix in the orthonormal 8-space.
    V=2*eye
    if code=='E8':
        V=V.copy()
        V[0]=1
        for i in range(1,7):V[i]=2*(eye[i]-eye[i+1])
        V[7]=2*(eye[6]+eye[7])
    G=np.array(obj['G']);U=np.array(obj['U'])
    assert np.array_equal(V@V.T,4*G) and U.shape==(8,4)
    X=rat_mod(V.T@U,2)
    assert np.all((X.T@X)%13==0)
    left=left_inverse(X)
    # For each column x of X check that Clifford multiplication by x kills the spinor.
    even=[m for m in range(16) if m.bit_count()%2==0]
    for x in X.T:
        r=np.zeros(16,np.int64)
        for z,m in zip(s,even):
            for i in range(4):
                v=x[i]+(5 if not (m&(1<<i)) else -5)*x[i+4]
                r[m^(1<<i)]+=z*v*(-1)**int((m% (1<<i)).bit_count())
        assert not np.any(r%13)
    return G,U,X,left
def actions(code,X,left,words):
    roots=[eye[i]-eye[i+1] for i in range(7)]
    roots+=([eye[0]+eye[1],np.ones(8,dtype=np.int64)] if code=='E8' else [eye[0]])
    refl=[(eye-2*int(inv[v@v])*np.outer(v,v))%13 for v in roots]
    sols=[]
    for w in words:
        Y=X
        for letter in w:Y=refl[int(letter)]@Y%13
        g=left@Y%13
        assert not np.any((X@g-Y)%13)
        sols.append(g)
    return sols
@lru_cache(None)
def spaces(d):
    # Column echelon forms, in the order used for witness identifiers.
    items=[]
    if d==0:return np.empty((1,4,0),dtype=np.int64)
    for piv in combinations(range(4),d):
        loc=[(i,j) for j in range(d) for i in range(piv[j]+1,4) if i not in piv]
        A=np.zeros((13**len(loc),4,d),np.int64)
        for j,i in enumerate(piv):A[:,i,j]=1
        for k,(i,j) in enumerate(loc):A[:,i,j]=(np.arange(len(A))//(13**k))%13
        items.append(A)
    A=np.concatenate(items)
    assert len(A)==[1,2380,31110,2380,1][d]
    return A
def wedge(A):
    d=A.shape[2]
    vals=[]
    for ix in combinations(range(4),d):
        z=np.zeros(len(A),np.int64)
        for pi in permutations(range(d)):
            sign=(-1)**sum(a>b for k,a in enumerate(pi) for b in pi[k+1:])
            w=np.full(len(A),sign,np.int64)
            for k,l in enumerate(pi):w*=A[:,ix[k],l]
            z+=w
        vals.append(z%13)
    D=np.stack(vals,axis=1)
    scale=inv[D[np.arange(len(A)),(D!=0).argmax(axis=1)]]
    assert np.all(scale)
    return (D*scale[:,None]%13)@(13**np.arange(D.shape[1]))
@lru_cache(None)
def ids(d):
    v=wedge(spaces(d))
    so=v.argsort()
    assert np.all(np.diff(v[so])>0)
    return v[so],so
def identify(B):
    d=B.shape[2]
    if not d:return np.zeros(len(B),np.int64)
    vals,idx=ids(d)
    code=wedge(B);loc=np.searchsorted(vals,code)
    assert np.array_equal(vals[loc],code)
    return idx[loc]
def orbits(d,gg):
    A=spaces(d);z=np.arange(len(A))
    if d in (0,4):return z
    for g in gg:
        idx=identify(g@A%13)
        assert len(set(map(int,idx)))==len(A)
        # Union-find with minimum orbit member at the root.
        for i,j in enumerate(idx):
            a=z[i];b=z[j]
            while z[a]!=a:a=z[a]
            while z[b]!=b:b=z[b]
            z[max(a,b)]=min(a,b)
    while np.any(z!=z[z]):z=z[z]
    return z
def contain(V,W):
    # V is a batch of column echelon forms, W one vector per form.
    if not V.shape[2]:return not np.any(W%13)
    idx=(V!=0).argmax(axis=1)
    return not np.any((V@np.take_along_axis(W,idx,axis=1)[...,None]-W[...,None])%13)
counts=Counter()
def witnesses(G,U,m,sign,rows):
    if not rows:return
    # Each row supplies a compact integer vector and the spaces that can occur
    # at indices <= 6. Expand into all 13 columns before taking moments.
    k=12//m
    X=np.array([v for v,spaces_ in rows],np.int64).reshape(len(rows),k,8)
    assert np.max(np.abs(X))<100000
    Y=np.zeros((len(rows),13,8),np.int64)
    for r in range(k):
        for j in range(m):Y[:,pow(2,r+k*j,13)]=X[:,r]*sign**j
    Y[:,0]=-Y.sum(axis=1)
    assert not np.any(Y.sum(axis=1))
    norm=((Y@G)*Y).sum(axis=(1,2))
    assert np.all(norm%26==0) and np.all((norm>0)&(norm<130))
    counts.update((m,sign,int(n//13)) for n in norm)
    L=left_inverse(U)
    for t in range(1,12):
        w=np.array([pow(j,t,13) for j in range(13)])@Y%13
        if not np.any(w):continue
        e=min(t,12-t)
        if e==6:
            assert not np.any(w@G@U%13)
            continue
        for d in range(5):
            idx=[i for i,(_,a) in enumerate(rows) if a[e][0]==d]
            if not idx:continue
            js=[rows[i][1][e][1] for i in idx]
            B=spaces(d)[js]
            a=w[idx]
            if t<6:
                b=a@L.T%13
                assert not np.any((b@U.T-a)%13) and contain(B,b)
            else:assert not np.any(((a@G@U%13)[:,None,:]@B)%13)
def pairs(entries,acts):
    B={(d,i) for d,i,h,k,_,_ in entries if not k}
    out=set()
    for d,i,h,k,_,_ in entries:
        if h:continue
        V=spaces(d)[i]
        if d==4:
            out.update((b,(d,i)) for b in B);continue
        for b in range(d+1):
            mats=spaces(b)
            mats=mats[~mats[:,d:,:].any(axis=(1,2)),:d,:]
            js=identify((V@mats)%13)
            out.update(((b,int(j)),(d,i)) for j in js if (b,int(acts[b][j])) in B)
    return out
def main():
    objs=json.loads((root/'inputs'/'sub13.json').read_text())
    lookup={(d['code'],d['j']):d for d in objs}
    ct=Counter();done=set()
    for code,j,n,s,words in polar():
        name=f'{code}-{j}';assert name not in done
        done.add(name);ct[code]+=n
        D=get(name)
        G,U,X,left=polar_data(code,s,D)
        if D['f6']:
            witnesses(G,U,6,1,[(D['f6'],{})]);ct['fixed6']+=1;continue
        W=actions(code,X,left,words)
        gens=[np.array(a) for a in lookup[code,j]['gens']]
        assert all(any(np.array_equal(g,a) for a in W) for g in gens)
        acts=[orbits(d,gens) for d in range(5)]
        entries=D['entries']
        seen={(d,i) for d,i,h,k,_,_ in entries}
        assert len(entries)==len(seen)
        assert seen=={(d,int(i)) for d in range(5) for i in np.unique(acts[d])}
        ct['subspaces']+=len(entries)
        witnesses(G,U,4,1,[(h,{4:(d,i)}) for d,i,h,k,_,_ in entries if h])
        witnesses(G,U,4,-1,[(k,{2:(d,i)}) for d,i,h,k,_,_ in entries if k])
        raw=get(name+'-chains')
        req=pairs(entries,acts)
        assert len(req)==len(raw) and req=={(tuple(b),tuple(v)) for b,v,w,c in raw}
        assert all(w for b,v,w,c in raw)
        witnesses(G,U,2,1,[(w,{2:b,4:v}) for b,v,w,c in raw])
        ct['pairs']+=len(raw)
        print(name,len(entries),len(raw),flush=True)
    assert len(done)==30 and ct['E8']==ct['I8']==10462480
    print('Orbit coverage',ct)
    print('Witnesses by orbit length, sign and norm',counts)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    main()
