from mixdata import *
inv17=np.array([0]+[pow(i,-1,17)for i in range(1,17)],np.int32)
def normalize(X):
    v=X%17
    orig=v.shape
    v=v.reshape(-1,orig[-1])
    f=v[np.arange(len(v)),(v!=0).argmax(axis=1)]
    assert np.all(f)
    return ((v*inv17[f,None])%17).reshape(orig)
@lru_cache(None)
def all_lines(n):
    return np.vstack([np.hstack([np.zeros((17**k,n-1-k),np.int32),np.ones((17**k,1),np.int32),(np.arange(17**k)[:,None]//(17**np.arange(k)))%17])for k in range(n)]).astype(np.int32)
@lru_cache(None)
def lookup(n):
    tab=np.full(17**(n-1)*2,-1,np.int32)
    X=all_lines(n)
    tab[X@np.power(17,np.arange(n)[::-1])]=np.arange(len(X))
    return tab
def code(X):
    n=X.shape[-1]
    return lookup(n)[normalize(X)@np.power(17,np.arange(n,dtype=np.int32)[::-1])]
def get_perms(g):
    n=len(g[0]);L=all_lines(n)
    return np.stack([code(L@b.T.astype(np.int32)) for b in g if not np.array_equal(b,16*np.eye(n))])
def orbit(perms,x):
    seen=np.zeros(perms.shape[-1],np.uint8)
    Q=np.atleast_1d(x)
    while Q.size:
        seen[Q]=1
        neighbors=perms[:,Q].ravel()
        Q=neighbors[seen[neighbors]==0]
        if len(Q)>5:Q=np.unique(Q)
    return np.flatnonzero(seen)
def orbreps(perms,x):
    seen=x.copy()
    while not np.all(seen):
        i=np.argmin(seen)
        b=orbit(perms,i)
        seen[b]=1
        yield i,b
def lag4():
    L=[[[0,0,1,0],[0,0,0,1]]]
    for a,b in all_lines(2).tolist():
        for t in range(17):
            L.append([[a,b,t if a else 0,0 if a else t],[0,0,-b,a]])
    L.extend([[[1,0,t,u],[0,1,u,v]]for t,u,v in product(range(17),repeat=3)])
    return np.array(L,dtype=np.int32)%17
def frame(B):
    n=len(B)
    V=np.eye(n,dtype=np.int32)
    a,b=[],[]
    for i in range(n//2):
        x=V[0];k=V@B@x%17;j=np.flatnonzero(k)[0]
        y=V[j]*(17-inv17[k[j]])%17
        a.append(x);b.append(y)
        V=(V+np.outer(V@B@y,-x)+np.outer(k,y))%17
        V=np.delete(V,[0,j],axis=0)
    T=np.stack(a+b)
    I=np.eye(n//2);Z=np.zeros_like(I)
    assert not np.any((T@B@T.T-np.block([[Z,I],[-I,Z]]))%17)
    return T
def orthcomp(x,B):
    n=len(x)
    a=x@B%17;j=np.flatnonzero(a)[0];i=np.flatnonzero(x)[0]
    if j==i:j=np.flatnonzero(a)[1]
    inds=np.delete(np.arange(n),[i,j])
    V=np.eye(n,dtype=np.int32)[inds]
    V[:,j]=(-a[inds]*inv17[a[j]])%17
    assert not np.any(V@B@x%17)
    return (frame(V@B@V.T%17)@V)%17
def rank3test(B,seen,reps,perms,verbose=False):
    P=lag4()
    L=all_lines(6);E=all_lines(3)
    total=0;mini=[]
    # Only flag representatives with no point in earlier orbits can be new.
    taboo=seen.copy()
    for ii,ind in enumerate(reps):
        t=L[ind];H=orthcomp(t,B)
        W=np.empty((len(P),3,6),dtype=np.int32)
        W[:,0]=t;W[:,1:]=P@H%17
        for offset in range(0,len(E),8):
            if not W.size:break
            f=code(E[offset:offset+8]@W)
            W=W[~taboo[f].any(axis=1)]
        if len(W) and verbose:say(ii,ind,len(W))
        if len(W):mini.extend(W.tolist())
        total+=len(W)
        taboo[orbit(perms,ind)]=1
    say('survivors',total)
    return mini
