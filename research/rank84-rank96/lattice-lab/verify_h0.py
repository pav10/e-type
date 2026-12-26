"""Check the full 979,200-element gluing family with independent orbit coverage.

Only Python 3.10+ and numpy are needed. Nothing from the matching search is used.
"""
import json
import numpy as np
from pathlib import Path
from collections import Counter
root=Path(__file__).resolve().parent
def read(f):return json.loads((root/f).read_text())
def mat(A):return np.array(A,dtype=np.int64)
def eq(A,B):assert np.array_equal(A,B)
def mod(A):return (A%2).astype(np.uint8)
def eq2(A,B):eq(mod(A),mod(B))
def rank(A):
    A=mod(A).copy()
    r=0
    for j in range(A.shape[1]):
        ix=np.flatnonzero(A[r:,j])
        if not len(ix):continue
        i=ix[0]+r
        A[[i,r]]=A[[r,i]]
        b=A[:,j].copy();b[r]=0
        A^=b[:,None]*A[r]
        r+=1
    return r,A
def inverse(A):
    n=len(A)
    r,X=rank(np.column_stack((A,np.eye(n,dtype=np.uint8))))
    eq(X[:,:n],np.eye(n))
    return X[:,n:]
def group(gens):
    T=[np.eye(8,dtype=np.uint8)];seen={T[0].tobytes()}
    for z in T:
        for g in gens:
            v=mod(z@g)
            if v.tobytes() not in seen:
                seen.add(v.tobytes());T.append(v)
    return np.array(T)
def allmaps():
    enc=[];sizes=[]
    for l in (root/'inputs/h0orbits.out').read_text().splitlines():
        code,n=map(int,l.split())
        enc.append(code);sizes.append(n)
    a=np.array(enc,dtype=np.uint64)
    return ((a[:,None,None]>>(np.arange(8,dtype=np.uint64)[:,None]+8*np.arange(8,dtype=np.uint64)))&1).astype(np.uint8),sizes
def main():
    j=read('proofs/glue48.json')
    g=mat(j['G']);s=mat(j['sigma']);t=mat(j['gensT'])
    w=read('inputs/h0W.json')
    y=mat(w['Y']);W=mod(mat(w['W']));I=np.eye(48,dtype=np.uint8)
    for h in list(t)+[s,y]:
        assert np.max(abs(h))<10**5 and np.max(abs(g))<10**4
        eq(h.T@g@h,g)
    eq(y@s,s@s@y)
    # The irreducible order-13 polynomial and dimension of the fixed space.
    s=mod(s);y=mod(y);t=mod(t)
    D=I.copy();V=0*I
    for k in range(13):V=mod(V+D);D=mod(D@s)
    eq(V,0*I);eq(D,I)
    z=mod(y@y)
    assert rank(z^I)[0]==40
    eq2(z@W,W)
    P=np.column_stack([np.linalg.matrix_power(s,i)@W for i in range(6)])&1
    Pinv=inverse(P)
    R,A,T,F=[mod(mat(w[x])) for x in ('R','A','T','P')]
    J=mod(sum(np.linalg.matrix_power(s,i) for i in [1,3,4,9,10,12]))
    eq2(W@R,J@W)
    I8=I[:8,:8].copy()
    eq2(R@R+R,I8)
    eq2(W.T@mod(g)@s@W,A)
    eq(A.T,A);eq2(R.T@A,A@R);Ai=inverse(A)
    assert not np.any(A.diagonal()) and not np.any((A@R).diagonal()%2)
    eq2(t@W,W@T)
    eq2(y@W,W@F)
    eq2(F@F,I8)
    eq2(t@s,s@t);eq2(t@z,z@t)
    T=group(T);assert len(T)==6
    # Every induced isometry respects both A and multiplication by F4.
    U,sizes=allmaps();assert len(U)==7375
    eq2(U@R,R@U)
    assert np.all((U.transpose(0,2,1)@A@U-A)%2==0)
    # Cover directly by at most 144 transforms per orbit, independently of
    # the C++ generation procedure. Finite field arithmetic is only mod 2.
    seen=set()
    for start in range(0,len(U),128):
        B=U[start:start+128]
        X=mod(Ai@B.transpose(0,2,1)@A)
        Y=np.stack((B,X,mod(F@B@F),mod(F@X@F)),axis=1)
        V=mod(T[None,None,:,None]@Y[:,:,None,None]@T[None,None,None,:])
        codes=np.packbits(V.reshape(len(B),144,64),axis=2).copy().view(np.uint64).reshape(len(B),144)
        for j0,c in enumerate(codes):
            vals=set(map(int,c))
            assert len(vals)==sizes[start+j0] and seen.isdisjoint(vals)
            seen.update(vals)
    assert len(seen)==4**4*(4**2-1)*(4**4-1)==979200
    print('Full symplectic group covered. Isometries',len(seen),'representatives',len(U),flush=True)
    records=read('proofs/h0witnesses.json')
    assert len(records)==len(U)
    Z=mat([records[str(i)] for i in range(len(U))])
    assert Z.shape==(7375,2,48) and np.max(abs(Z))<10**5
    norms=(Z@g*Z).sum(axis=2)
    assert np.all((norms.sum(axis=1)>0)&(norms.sum(axis=1)<=16))
    # In the basis P the gluing map has six equal 8 by 8 blocks.
    pairs=mod(mod(Z)@Pinv.T).reshape(-1,2,6,8)
    eq2(U[:,None]@pairs[:,0,:,:,None],pairs[:,1,:,:,None])
    # Optionally also verify each lift as a quadratic isometry in P/2P.
    Q=P.T.astype(np.int64)@g@P
    V=np.triu(Q,1)+np.diag(Q.diagonal()//2)
    for start in range(0,len(U),512):
        B=U[start:start+512]
        Y=np.kron(np.eye(6,dtype=np.uint8),B)
        assert np.all((Y.transpose(0,2,1)@mod(Q)@Y-mod(Q))%2==0)
        assert np.all((((mod(V)@Y)*Y).sum(axis=1)%2)==mod(V.diagonal()))
    print('All pairs checked in the original lattice',Counter(map(tuple,norms.tolist())))
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    main()
