from Pglue import *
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
if __name__=='__main__':
    f=np.load(OUT/'Pcov3.npz')
    B=arr(rad(3)[5]).astype(np.int32)
    mini=rank3test(B,f['seen'],f['reps'],f['perms'],True)
    mkout(OUT/'PSurv.json',mini)
