"""Independent check of the split 17:8 descent. Python 3, NumPy and C++17.
This verifier works directly in doubled orthonormal coordinates for D12+,
checks orbit coverage by breadth-first expansion, and checks all moments.
"""
from pathlib import Path
from itertools import combinations,product
from tempfile import TemporaryDirectory
from collections import Counter
import json,subprocess
import numpy as np
root=Path(__file__).resolve().parent
def data(f):
    return json.loads((root/f).read_text())
def arr(x):
    r=np.array(x,dtype=np.int64)
    assert np.all(abs(r)<1000)
    return r
def candidates(G,J,reduction):
    with TemporaryDirectory() as tmp:
        exe=Path(tmp)/'roots'
        subprocess.run(['g++','-std=c++17','-O3',root/'roots17.cpp','-o',exe],check=True)
        lines=subprocess.check_output([exe],text=True).splitlines()
    assert len(lines)==len(reduction)==100 and len(J)==10
    I=np.eye(12,dtype=np.int64)
    D=2*I
    D[:,0]=1
    for i in range(1,11):D[i+1,i]=-2
    D[10,11]=2
    assert np.array_equal(D.T@D,4*G)
    for row,(j,s,t) in zip(lines,reduction):
        typ,sep,spin,*ex=map(int,row.split())
        Z=I.copy();Z[np.triu_indices(12)]=ex
        Z+=np.triu(Z,1).T
        if spin:Z[0,:]*=-1;Z[:,0]*=-1
        assert np.array_equal(Z@Z,68*I)
        T=arr(t)
        assert s in [-1,1] and np.array_equal(T.T@G@T,G)
        # T sends the current coordinate lattice to representative j.
        # T^-1 is integral, and D^-1 is eliminated by multiplying on the right.
        K=np.rint(np.linalg.inv(T)).astype(np.int64)
        assert np.array_equal(K@T,I)
        assert np.array_equal(2*D@K@J[j],s*Z@D@K)
    for S in J:
        assert np.all((I+S)%2==0) and np.array_equal(S@S,17*I)
        assert np.array_equal(G@S,S.T@G)
def right_inverse(R):
    n,d=R.shape
    A=np.concatenate([R.T,np.eye(d,dtype=np.int64)],axis=1)%17
    for i in range(n):
        j=i+np.flatnonzero(A[i:,i])[0]
        A[[i,j]]=A[[j,i]]
        A[i]=A[i]*pow(int(A[i,i]),-1,17)%17
        for k in range(d):
            if i!=k:A[k]=(A[k]-A[k,i]*A[i])%17
    T=A[:n,n:].T
    assert np.array_equal(R@T%17,np.eye(n,dtype=int))
    return T
def plucker(Q):
    A=Q.transpose(1,0,2)
    Z=np.stack([np.sum(np.cross(A[i],A[j])*A[k],axis=1) for i,j,k in combinations(range(6),3)],axis=1)%17
    c=Z[np.arange(len(Z)),np.argmax(Z!=0,axis=1)]
    assert np.all(c)
    inv=np.array([0]+[pow(j,-1,17) for j in range(1,17)])
    B=(Z*inv[c,None]%17).astype(np.uint8)
    return B.view('V20').ravel().tolist()
def cover(G,S,R,H,gens,Q):
    assert np.all((R@S)%17==0) and np.all((R.T@H@R-G@S)%17==0)
    assert np.all((Q.transpose(0,2,1)@H@Q)%17==0)
    T=right_inverse(R);right_inverse(H)
    images=[]
    for g in gens:
        a=arr(g)
        assert np.array_equal(a.T@G@a,G) and any(np.array_equal(a@S,s*S@a) for s in [1,-1])
        z=R@a@T%17
        assert np.all((z@R-R@a)%17==0)
        images.append(z)
    seen=set()
    while len(Q):
        Y=[]
        for i,b in enumerate(plucker(Q)):
            if b not in seen:
                seen.add(b);Y.append(Q[i])
        if not Y:break
        Q=(np.array(images)[:,None]@np.array(Y)[None]%17).reshape(-1,6,3)
    assert len(seen)==2*18*290
def subspaces():
    for k in range(4):
        for I in combinations(range(3),k):
            c=[(i,j) for j,v in enumerate(I) for i in range(v+1,3) if i not in I]
            for x in product(range(17),repeat=len(c)):
                B=np.eye(3,dtype=np.int64)[:,list(I)]
                for ij,v in zip(c,x):B[ij]=v
                yield list(I),B
spaces=list(subspaces())
assert len(spaces)==616
def witness(Y,Q,R,H,U,kind,counts):
    k,w=Y
    assert k in (2,4,6,8)
    W=arr(w)
    assert W.shape==(96,) and W@Q@W==17*k
    counts[k]+=1
    D=R@W.reshape(8,12).T@powers%17
    assert np.all(D[:,[0,1,3,5,7]]==0)
    assert np.all((U.T@H@D[:,4])%17==0)
    if kind is None:
        assert np.all(D[:,[2,6]]==0)
    else:
        I,B=spaces[kind]
        X=U@B%17
        assert np.all((X.T@H@D[:,6])%17==0)
        if I:
            t=right_inverse(U.T).T@D[:,2]%17
            assert np.all((X@t[I]-D[:,2])%17==0)
        else:assert np.all(D[:,2]==0)
powers=arr([[pow(i,t,17) for t in range(8)] for i in range(8)])
def run():
    f=data('inputs/real17.json');G=arr(f['G']);J=arr(f['S'])
    candidates(G,J,f['reduction'])
    print('verified 100 coordinate matrices and 10 reductions',flush=True)
    sq={i*i%17 for i in range(1,17)}
    I=np.eye(12,dtype=np.int64)
    counts=[Counter(),Counter(),Counter()]
    for i,S in enumerate(J):
        R,H=map(arr,data('inputs/real17quot.json')[i])
        U=arr(data(f'inputs/real17flags-{i}.json')[0])
        cover(G,S,R,H,f['aut'][i][1],U)
        def P(r):
            if r==0:return 8*G
            return G@((S*(1 if r%17 in sq else -1)-I)//2)
        Q=np.block([[P(r-t) for r in range(8)] for t in range(8)])
        rows=data(f'proofs/real17/four-{i}.json')
        assert len(rows)==len(U)
        for j,y in enumerate(rows):
            if y is not None:
                witness(y,Q,R,H,U[j],None,counts[0]);continue
            neg=data(f'proofs/real17/neg-{i}-{j}.json')
            two=dict(data(f'proofs/real17/two-{i}-{j}.json'))
            assert len(neg)==616
            for a,w in enumerate(neg):
                witness(w or two[a],Q,R,H,U[j],a,counts[1 if w else 2])
        print('case',i,'covers 10440 spaces using',len(U),'representatives',flush=True)
    assert counts==[{8:3240},{8:35508,4:120},{8:84,6:16}]
    print('17:8 vector counts',counts)
if __name__=='__main__':run()
