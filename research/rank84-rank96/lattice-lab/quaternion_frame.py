"""O-linear isometries of rank-three quaternionic Hermitian lattices from a short rational basis."""
from verification_base import *
import numpy as np
from collections import Counter
def arr(X):return np.array(X.python(),np.int64)
def pack(X):return mat(X.tolist())
def spans(G,R,V):
    # rows of V are integer vectors in lattice coordinates
    W=V@np.concatenate([arr(A).T for A in R],axis=1)
    W=W.reshape(len(V),len(R),len(G))
    return W
def vectors(G,R,b):
    n,s,X=p.qfminim(G,b,100000)
    if not n:return
    assert n==2*len(X)
    V=arr(X).T
    V=np.vstack([V,-V])
    H=arr(G)
    W=spans(G,R,V);A=W@H
    keys=(A*V[:,None,:]).sum(axis=2)
    if max(abs(A).ravel())>10**7 or max(abs(W).ravel())>10**7:raise ArithmeticError
    return V,W,A,keys
def frame(G,R,d=3):
    n=len(G);assert n==d*len(R)
    for b in range(2,50,2):
        T=vectors(G,R,b)
        if T is None:continue
        V,W,A,K=T
        words=list(map(tuple,K.tolist()));ct=Counter(words)
        # Low number of choices first. Prefer nonorthogonal sequences.
        choice=[];basis=p.matrix(n,0)
        indices=np.arange(len(V))
        for i in range(d):
            if i:
                NZ=[(V@A[h].T!=0).any(axis=1)for h in choice]
                nonorth=sum(NZ)
            else:nonorth=np.zeros(len(V),np.int32)
            indices=sorted(range(len(V)//2),key=lambda k:(-nonorth[k],ct[words[k]],k))
            # rationally dependent if the whole orbit is in the current span
            if i:
                ker=arr(p.matkerint(tr(basis)))
                assert np.max(abs(ker))<10**12 and np.max(abs(V))<10**4
                mask=(V@ker!=0).any(axis=1)
                indices=[j for j in indices if mask[j]]
            if not indices:break
            k=indices[0]
            choice.append(k)
            basis=p.matconcat([basis,tr(pack(W[k]))])
            assert p.matrank(basis)==(i+1)*len(R)
        if len(choice)<d:continue
        C=A[choice]@V[choice].T
        inv=basis**-1;den=int(p.denominator(inv))
        return (b,C,arr(inv*den),den),T
    raise ArithmeticError
def isoms(F,G,R,first=False,T=None):
    b,C,I,den=F
    if T is None:T=vectors(G,R,b)
    if T is None:return
    V,W,A,K=T
    if abs(I).max()>10**10 or abs(W).max()>10**5:raise ArithmeticError
    opts=[np.flatnonzero((K==C[i,:,i]).all(axis=1))for i in range(len(C))]
    if any(not len(o)for o in opts):return
    assert len(C)==3
    for a in opts[0]:
        r=opts[1];r=r[(V[r]@A[a].T==C[0,:,1]).all(axis=1)]
        if not len(r):continue
        s=opts[2];s=s[(V[s]@A[a].T==C[0,:,2]).all(axis=1)]
        if not len(s):continue
        for x in r:
            u=s[(V[s]@A[x].T==C[1,:,2]).all(axis=1)]
            for y in u:
                M=W[[a,x,y]].reshape(len(G),len(G)).T@I
                if (M%den).any():continue
                yield M//den
                if first:return
def tinygens(group):
    dim=len(group[0]);U=np.eye(dim,dtype=np.int64)
    seen={U.tobytes()};todo=[U];gens=[]
    def insert(X):
        b=X.tobytes()
        if b not in seen:todo.append(X);seen.add(b)
    for a in group:
        if a.tobytes() in seen:continue
        gens.append(a)
        m=len(todo)
        for w in todo[:m]:insert(a@w)
        for i,w in enumerate(todo): 
            if i<m:continue
            for z in gens:insert(z@w)
            assert len(todo)<=len(group)
    assert len(seen)==len(group)
    return list(map(pack,gens))
def autos(G,R):
    F,T=frame(G,R)
    group=list(isoms(F,G,R,T=T))
    gs=tinygens(group)
    assert all(gram(x,G)==G and all(x*y==y*x for y in R)for x in gs)
    return len(group),gs,F
if __name__=='__main__':
    from mixcore import init
    G0,R0,_=init('Q')
    for i,f in enumerate(read(IN/'Qclasses.json')):
        P=mat(f['P'])/f['den'];G=gram(P,G0);R=[P**-1*r*P for r in R0]
        t=time.time();u,g,F=autos(G,R)
        say(i,'aut',u,'gens',len(g),'b',F[0],'time',time.time()-t)
        assert u==f['order']
