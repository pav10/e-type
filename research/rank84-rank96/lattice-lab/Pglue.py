from Plines import *
def rad(m):
    f=read(IN/f'Pnew{m}.json')
    G,S,T=map(lambda a:mat(f[a]),['G','S','T'])
    V=p.lift(p.matker(p.Mod(tr(p.matconcat([tr(G),tr(T-1)])),17)))
    assert len(V)==2*m
    U=tr(V)*G*S*V/17
    assert Z(U)
    B=p.lift(p.Mod(U,17));assert p.Mod(B+tr(B),17)==0 and det(B)%17
    i=[int(i)-1 for i in p.matindexrank(p.Mod(V,17))[0]]
    A=p.lift(p.Mod(tr(p.Mat([e(len(G))[j] for j in i])),17))
    D=p.lift(p.Mod(A*V,17)**-1*A)
    assert p.Mod(D*V-1,17)==0
    W=mat(f['W'])/f['den']
    return G,S,T,V,D,B,W
def autos(m):
    f=read(IN/f'Pnew{m}.json')
    P=mat(f['P'])/int(f['den'])
    O=structure()[3]
    G,S,T,V,D,B,W=rad(m)
    def lift(A):
        def row(i):
            return p.matconcat([sum(A[i*4+k,j*4]*w for k,w in enumerate(O))for j in range(m)])
        Y=tr(p.matconcat([tr(row(i))for i in range(m)]))
        X=W**-1*Y*W
        assert Z(X) and gram(X,G)==G and X*T==T*X and X*S==S*X
        b=p.lift(p.Mod(D*X*V,17))
        assert p.Mod(X*V-V*b,17)==0 and p.Mod(gram(b,B)-B,17)==0
        return X,b
    return [lift(P*mat(a)*P**-1)for a in f['aut']]
def witnesses(m):
    G,S,T,V,D,B,W=rad(m)
    H,K,d=fixed_model()
    f=read(OUT/f'lines{m}.json')
    x,z=[mat(f[key])/i for key,i in zip(['x','z'],f['den'])]
    M=mat(short_data().astype(int).tolist()[:1])
    X=short_data().astype(int)
    def get(ax,vx):
        a=(17*W**-1*ax*K)
        assert Z(a)
        return arr(a)@X[vx].T
    idx=np.unique((X@arr(d).T%17)@[1,17],return_index=True)[1]
    Y=np.hstack([get(w,idx) for w in [x,z]]+[get(x,[c for a,b,c,d0 in f['found']])+get(z,[d0 for a,b,c,d0 in f['found']])])
    L=arr(D)@Y%17
    assert not np.any((arr(V)@L-Y)%17)
    norms=(Y*(arr(G)@Y)).sum(axis=0)
    assert np.all(norms>0) and np.all(norms<=8*17**2) and np.all(norms%(2*17**2)==0)
    say('witnesses',Counter(norms//289))
    return Y.T,L.T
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
    tab=np.full(17**n,-1,np.int32)
    X=all_lines(n)
    tab[X@np.power(17,np.arange(n))]=np.arange(len(X))
    return tab
def code(X):
    n=X.shape[-1]
    return lookup(n)[normalize(X)@np.power(17,np.arange(n,dtype=np.int32))]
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
def coverage(m=3):
    G,S,T,V,D,B,W=rad(m)
    A=autos(m);Y,L=witnesses(m)
    say('generators',len(A))
    perms=get_perms([arr(b) for X,b in A])
    pts=code(L); good=orbit(perms,pts)
    say('covered',len(good),len(all_lines(2*m)))
    seen=np.zeros(perms.shape[1],np.uint8);seen[good]=1
    reps=list(orbreps(perms,seen))
    say('rest',len(reps),Counter(len(b)for i,b in reps))
    np.savez_compressed(OUT/f'Pcov{m}.npz',seen=seen,reps=np.array([i for i,b in reps]),perms=perms,Y=Y,gens=np.array([arr(X) for X,b in A],dtype=np.int16))
if __name__=='__main__':
    p.allocatemem(1200000000,silent=True)
    coverage()
