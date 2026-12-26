"""Coordinates on the binary commuting algebra of the index-two subgroup H0."""
from glue import *
from functools import lru_cache
def ker2(A):
    return arr(p.lift(p.matker(p.Mod(mat(A.tolist()),2))),np.uint8)
def inv2(A):
    return arr(p.lift(p.Mod(mat(A.tolist()),2)**-1),np.uint8)
def piv2(A):
    return np.array([int(x)-1 for x in p.matindexrank(p.Mod(mat(A.tolist()),2))[1]])
def normalize2():
    G,S,H,T,I=getdata()
    n0=read(IN/'h0.json')
    L=[np.asarray(t,np.int64) for t in n0['gens']];assert np.array_equal(S,L[0])
    D=closure(H,I)
    order2=np.linalg.matrix_power(S,2)
    y=next(a for a in D if np.array_equal(a@S,order2@a))
    assert any(np.array_equal(h,y@y) for h in closure(L,I))
    Y=(y%2).astype(np.uint8)
    W=ker2((Y@Y-I)%2)
    assert W.shape==(48,8)
    Wj=piv2(W.T);Wi=inv2(W[Wj])
    def induced(h):
        V=h@W&1;M=Wi@V[...,Wj,:]&1
        assert np.array_equal(W@M&1,V)
        return M
    B=np.array(n0['B'],np.uint8)
    reps=induced(B)
    assert len(piv2(reps.reshape(32,64).T))==32
    s=S.astype(np.uint8)&1;P=induced(Y);ts=induced((np.asarray(T)%2).astype(np.uint8)&1)
    gamma=sum(np.linalg.matrix_power(s,j) for j in [1,3,4,9,10,12])&1
    R=induced(gamma)
    assert np.all((R@R+R+np.eye(8,dtype=np.uint8))%2==0)
    A=W.T@(G%2)@s@W&1
    say('fixed space form',A,'rank',len(piv2(A)))
    assert np.array_equal(A,A.T) and len(piv2(A))==8
    assert np.array_equal(R.T@A&1,A@R&1)
    assert np.all((R@reps-reps@R)%2==0)
    for a in B:assert all(not np.any((a@g-g@a)&1) for g in L)
    cols=[];I8=np.eye(8,dtype=np.uint8)
    for z in I8:
        V=np.column_stack(cols+[z,R@z&1])
        if len(piv2(V))==len(cols)+2:cols.extend([z,R@z&1])
        if len(cols)==8:break
    U=np.column_stack(cols);V=inv2(U)
    R=V@R@U&1;A=U.T@A@U&1;ts=V@ts@U&1;P=V@P@U&1;reps=V@reps@U&1
    say('gamma',R,'form',A,'normalizer',P)
    o=dict(A=A.tolist(),R=R.tolist(),T=ts.tolist(),P=P.tolist(),basis=reps.tolist(),Y=ml(mat(y.tolist())),W=(W@U&1).tolist())
    mkout(IN/'h0W.json',o)
if __name__=='__main__':normalize2()
