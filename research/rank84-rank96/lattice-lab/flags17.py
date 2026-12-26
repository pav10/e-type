"""Classify the C4 subspaces in the conductor-17 extension with complement of order eight."""
from real17 import *
from itertools import permutations
def arr(M):return np.array(ml(M),np.int64)
def hyperbolic(H):
    d=len(H)
    if d==0:return p.matrix(0,0)
    h=p.Mod(H,17)
    for k in range(1,d+1):
        a=next((col([1]+list(u)+[0]*(d-k)) for u in product(range(17),repeat=k-1) if q(col([1]+list(u)+[0]*(d-k)),h)==0),None)
        if a is not None:break
    assert a is not None
    c=h*a;t=next(i for i,z in enumerate(c) if z!=0)
    b=e(d)[t]/c[t];b-=a*(q(b,h)/2)
    assert tr(a)*h*b==1 and q(b,h)==0
    if d==2:return p.Mat([a,b])
    X=p.matker(tr(p.Mat([h*a,h*b])))
    K=X*hyperbolic(gram(X,h))
    return p.Mat([a]+list(K[:d//2-1])+[b]+list(K[d//2-1:]))
def subs3():
    # k-space of F17^3, complement of orthogonal space, and perpendicular
    for k in range(4):
        for I in combinations(range(3),k):
            E=e(3);Y=p.Mat([E[i] for i in I]) if k else p.matrix(3,0)
            places=[(i,j) for j,d in enumerate(I) for i in range(d+1,3) if i not in I]
            for nums in product(range(17),repeat=len(places)):
                B=np.zeros((3,k),np.int64)
                for j,i in enumerate(I):B[i,j]=1
                for ij,z in zip(places,nums):B[ij]=z
                if not k:yield B,B,np.eye(3,dtype=np.int64)
                else:
                    K=p.lift(p.matker(p.Mod(tr(mat(B.tolist())),17)))
                    yield B,arr(Y),arr(K) if len(K) else np.zeros((3,0),np.int64)
@lru_cache(None)
def sublist():return list(subs3())
@lru_cache(None)
def polar():
    q=[]
    for B,C,K in sublist():
        k=B.shape[1]
        for vals in product(range(17),repeat=k*(k-1)//2):
            M=np.zeros((k,k),np.int64)
            for (i,j),v in zip(combinations(range(k),2),vals):M[i,j]=v;M[j,i]=-v
            U=np.zeros((6,3),np.int64)
            U[:3,:k]=B;U[3:,:k]=C@M;U[3:,k:]=K;q.append(U)
    assert len(q)==10440
    return np.array(q,np.int64)%17
def plucker(C):
    p0=[]
    n=C.shape[1]
    if C.shape[2]==3:
        for i,j,k in combinations(range(n),3):
            prod=(C[:,i]*np.cross(C[:,j],C[:,k])).sum(axis=1)
            p0.append(prod)
    elif C.shape[2]==2:
        for i,j in combinations(range(n),2):p0.append(C[:,i,0]*C[:,j,1]-C[:,j,0]*C[:,i,1])
    else:p0=[C[:,i,0] for i in range(n)]
    A=np.stack(p0,axis=1)%17
    inv=np.array([0]+[pow(i,-1,17) for i in range(1,17)],np.int64)
    mult=inv[A[np.arange(len(C)),np.argmax((A!=0),axis=1)]]
    assert np.all(mult)
    z=(mult[:,None]*A%17).astype(np.uint8)
    return z.view('S'+str(z.shape[1])).reshape(-1)
def orbits(Q,gens):
    Z=plucker(Q)
    idx=Z.argsort();B=Z[idx]
    assert not np.any(B[1:]==B[:-1])
    perm=[]
    for g in gens:
        t=plucker(g@Q%17)
        p0=idx[np.searchsorted(B,t)]
        assert np.array_equal(Z[p0],t)
        perm.append(p0)
    R=np.arange(len(Z))
    while True:
        z=R.copy()
        for t in perm:R=np.minimum(R,R[t])
        if np.array_equal(R,z):break
    return np.flatnonzero(R==np.arange(len(Z))),R,perm
def flags(S,G,gens):
    R,H=quotient(G,S)
    B=hyperbolic(H)
    C=arr(p.lift(B))
    L=arr(p.lift(p.matinverseimage(p.Mod(R,17),p.Mod(e(6),17))))
    U=C@polar()%17
    assert np.all((U.transpose(0,2,1)@arr(H)@U)%17==0)
    gs=[arr(R)@np.array(a)@L%17 for a in gens]
    assert all(np.all((arr(R)@np.array(a)-b@arr(R))%17==0) for a,b in zip(gens,gs))
    orbs,pos,perm=orbits(U,gs)
    return U,orbs,gs
def go():
    f=read(IN/'real17.json');G=mat(f['G'])
    for i,S in enumerate(f['S']):
        U,ix,gs=flags(mat(S),G,f['aut'][i][1])
        say(i,'orbits',len(ix))
        mkout(IN/f'real17flags-{i}.json',[U[ix].tolist(),list(map(int,ix)),[g.tolist() for g in gs]])
if __name__=='__main__':go()
