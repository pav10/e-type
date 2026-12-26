from Q13graph import *
from quaternion_frame import vectors
# Frame tests with additional invariant scalar products for each image.
def codes(A):
    X=np.ascontiguousarray(A)
    return X.view(f'V{X.shape[1]*X.itemsize}').ravel()
def refine(G,T):
    V,W,A,K=T
    Vg=V@arr(G)
    m=len(V)
    assert np.max(abs(Vg))<10**6 and np.max(abs(V))<10**4
    # Include the norms and the scalar inner-product distributions.
    values,inverse,count=np.unique(K,axis=0,return_inverse=True,return_counts=True)
    inverse=inverse.ravel()
    hist=[K]
    for i in range(len(values)):
        X=V[inverse==i]
        q=((Vg@(X.T@X))*Vg).sum(axis=1)
        hist.append(q[:,None])
        if len(X)*len(V)<=5000000:
            Y=np.abs((Vg.astype(float)@X.T.astype(float)).astype(np.int64))
            assert Y.max()<64
            y=np.bincount((Y+64*np.arange(m)[:,None]).ravel(),minlength=m*64).reshape(m,64)
            hist.append(y[:,1:Y.max()+1])
    H=np.column_stack(hist)
    # Compress each profile to an invariant label.
    d,l,c=np.unique(H,axis=0,return_inverse=True,return_counts=True)
    l=l.reshape(-1)
    keys=(d.shape,d.tobytes(),tuple(map(int,c)))
    return l,keys
def shells(G,R):
    n=len(G)
    for b in [4,8,10,12,14,16]:
        T=vectors(G,R,b)
        if T is None:continue
        V,W,A,K=T
        L=W.reshape(-1,n)
        assert abs(L).max()<100000
        if p.matrank(pack(L.T@L))<n:continue
        break
    else:raise ArithmeticError
    prof,key=refine(G,T)
    return key,(V,W,A,prof),b
def select(T,b):
    V,W,A,l=T
    n=len(V[0]);d=n//8
    old=l[:,None];M=p.matrix(n,0)
    inds=[];choices=[]
    mask=np.ones(len(V),bool)
    for j in range(d):
        U=old.copy()
        D,inv,cnt=np.unique(codes(U),return_inverse=True,return_counts=True)
        opts=np.flatnonzero(mask)
        counts=cnt[inv[opts]]
        r=opts[np.argmin(counts)]
        choices.append(int(counts.min()));inds.append(int(r))
        M=p.matconcat([M,tr(pack(W[r]))])
        if j+1<d:
            Z=arr(p.matkerint(tr(M)))
            assert abs(Z).max()<10**11
            mask=(V@Z!=0).any(axis=1)
            old=np.column_stack([old,V@A[r].T])
    D=tr(M)**-1
    den=int(p.denominator(D))
    I=arr(tr(D)*den)
    C=A[inds]@V[inds].T
    return C,I,den,inds,l[inds],choices
def isom(F,T,given=()):
    C,I,den,inds,ls,choices=F
    V,W,A,l=T
    assert abs(I).max()<10**11
    opts=[np.flatnonzero(l==y)for y in ls]
    for j,k in enumerate(given):opts[j]=np.array([k],np.int64)
    n=len(I)
    def branch(seq,remaining):
        j=len(seq)
        for x in remaining[0]:
            Q=seq+[x]
            if len(remaining)==1:
                Y=W[Q].reshape(n,n).T@I
                if not (Y%den).any():return Y//den
                continue
            poss=[]
            for i,h in enumerate(remaining[1:],start=j+1):
                y=h[(V[h]@A[x].T==C[j,:,i]).all(axis=1)]
                if not len(y):break
                poss.append(y)
            else:
                result=branch(Q,poss)
                if result is not None:return result
        return None
    return branch([],opts)
def getgroup(F,T,G,R):
    C,I,den,inds,ls,choices=F;V,W,A,l=T
    order=1;gens=[]
    for j in reversed(range(len(inds))):
        cand=np.flatnonzero(l==ls[j])
        for i in range(j):
            cand=cand[(V[cand]@A[inds[i]].T==C[i,:,j]).all(axis=1)]
        assert len(cand)==choices[j]
        look={V[i].tobytes():int(i)for i in cand}
        orb={inds[j]}
        def expand():
            q=list(orb)
            for i in q:
                for h in gens:
                    k=look[(h@V[i]).tobytes()]
                    if k not in orb:orb.add(k);q.append(k)
        expand()
        for x in cand:
            if x in orb:continue
            a=isom(F,T,inds[:j]+[x])
            if a is None:continue
            h=pack(a)
            assert gram(h,G)==G and all(h*r==r*h for r in R)
            gens.append(a)
            expand()
        order*=len(orb)
    return int(order),list(map(pack,gens))
def verify_saved():
    G0,R0,_=initial()
    for i,d in enumerate(read(IN/'Q13all.json')):
        t=time.process_time()
        P=mat(d['P'])/d['den']
        G=gram(P,G0);R=[P**-1*r*P for r in R0]
        key,T,b=shells(G,R)
        F=select(T,b)
        n,g=getgroup(F,T,G,R)
        say(i,'choices',F[-1],'order',n,'expected',d['order'],'time',round(time.process_time()-t,3))
        assert n==d['order']
if __name__=='__main__':verify_saved()
