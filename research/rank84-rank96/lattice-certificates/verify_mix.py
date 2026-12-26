"""The P and Q representations and their joint local algebra."""
from mixgeom import *
from sl17 import mul,order,I
def group_matrices():
    # Right cosets act on columns, hence the order XY -> M_Y M_X.
    std=[(0,1,16,0),(1,1,0,1)]
    M=[]
    for typ in ['P','Q']:
        G,S,T,O,B,R=structure(typ)
        d=16 if typ=='P' else 8
        assert G==tr(G) and is_even(G) and p.qfsign(G)==[32,0]
        assert gram(S,G)==gram(T,G)==G and S**2==-1 and T**17==1
        assert det(T-1)!=0
        assert det(G)==(17**4 if typ=='P' else 1) and Z(17*G**-1)
        if typ=='P':assert min(int(G[i,i])for i in range(32))==6
        for i,X in enumerate(O):
            assert Z(X) and X*S==S*X and X*T==T*X
            adj=G**-1*tr(X)*G
            for j,Y in enumerate(O):
                assert p.trace(adj*Y)==d*B[i,j]
                assert Y*X==sum(v*h for v,h in zip(R[i][j],O))
        a,b=arr(S),arr(T)
        assert max(abs(a).max(),abs(b).max())<10**6
        nodes={I:np.eye(32,dtype=np.int64)};todo=[I]
        wt={1:16,2:-16,3:-2,6:2,9:1 if typ=='P' else -2,18:-1 if typ=='P' else 2,17:-1,34:1}
        for g in todo:
            x=nodes[g]
            assert abs(x).max()<10**8 and np.trace(x)==2*wt.get(order(g),0)
            for z,f in zip((a,b),std):
                v=mul(g,f);y=z@x
                if v in nodes:assert np.array_equal(nodes[v],y)
                else:nodes[v]=y;todo.append(v)
        assert len(nodes)==4896
        M.append(np.stack([nodes[g].reshape(-1)for g in sorted(nodes)]))
    return M
def ranks():
    A,B=group_matrices()
    AB=np.hstack((A,B))
    # Showing the target rank on a minor suffices by the upper bounds.
    rng=np.random.default_rng(127)
    for X,l,r in [(AB,2,384),(A,3,256),(B,3,128),(AB,17,356)]:
        i=rng.permutation(len(X))[:r+128];j=rng.permutation(X.shape[1])[:r+256]
        D=mat((X[i][:,j]%l).tolist())
        k=p.matrank(p.Mod(D,l));say('group image',l,r,'minor rank',k)
        if k<r:
            D=mat((X[i]%l).tolist());k=p.matrank(p.Mod(D,l))
        assert k==r
def check_tensor(P,typ,W,M):
    G,S,T,O=B0=structure(typ)[:4]
    m=len(M)//32
    assert is_even(M) and gram(W,diag(G,m))==M
    def assemble(v):
        return tr(p.matconcat([tr(sum(y*z for y,z in zip(v[i*len(O):(i+1)*len(O)],O)))for i in range(m)]))
    A=p.matconcat([assemble(v)for v in P])
    Y=W**-1*A
    assert Z(Y) and abs(det(p.mathnf(Y,4)[0]))==1
    return [W**-1*diag(t,m)*W for t in [S,T]]
def checkP(m):
    f=read(IN/f'Pnew{m}.json')
    P=mat(f['P'])/f['den']
    H,R,_=init('P',m)
    R1=[P**-1*x*P for x in R]
    assert all(Z(a)for a in R1)
    M=gram(P,H)
    # The quaternionic Hermitian form is recovered by trace pairings.
    O=structure('P')[3]
    D=structure('P')[4]
    if m==2:
        U=mat([[1,1,0,0,1,1,-1,-1],[0,0,1,1,1,1,1,1]])
        assert Z(P) and abs(det(P))==9 and p.Mod(U*P,3)==0
    else:
        assert abs(p.matdet(P))==1 and Z(M) and p.qfminim(M,2,1)[0]==0
    for y in P:
        N=tr(y)*H*P
        Z1=tr(p.Mat([tr(N*x) for x in R1]))
        assert Z(D**-1*Z1)
    A,s=p.qfauto([M]+[M*x for x in R1[1:]])
    assert int(A)==f['order']==(720 if m==2 else 12096)
    G,S,T,V,U,B,W=rad(m)
    assert G==tr(G) and det(G)==17**(4*m)*(3**32 if m==2 else 1)
    assert check_tensor(P,'P',W,G)==[S,T]
    assert p.matrank(p.Mod(p.matconcat([V,S*V]),17))==4*m
    assert p.Mod(gram(V,G)/17,17)==0
    a=autos(m)
    say('P',m,'Hermitian automorphism group',A,'radical at 17',len(V)*2)
    return a
def mixed_case(gens):
    G,S,T,H,J,K,E,A=mixed()
    maps=hommod([red(S,E),red(T,E)],[J,K])
    Y=anti(A,H,maps)
    assert len(maps)==8 and len(Y)==720
    F=mat(read(IN/'mixed3.json'))
    assert any(np.array_equal(x,arr(F))for x in Y)
    R=[arr(red(x,E)) for x,b in gens]
    start=arr(F)
    seen={start.tobytes()};todo=[start]
    for x in todo:
        for r in R:
            y=x@r%3
            if y.tobytes() not in seen:
                todo.append(y);seen.add(y.tobytes())
        assert len(seen)<=720
    assert seen=={np.ascontiguousarray(u,dtype=np.int64).tobytes() for u in Y}
    w=col(read(IN/'mixedw.json'))
    L0=dsum(G,3*H)
    assert q(w,L0)==9*6
    R=p.Mod(tr(p.matconcat([tr(E),tr(F)])),3)
    assert R*p.matinverseimage(R,p.Mod(w,3))==p.Mod(w,3)
    say('All',len(Y),'glues at three, one orbit, norm 6')
def pureP(gens):
    G,S,T,V,U,B,W=rad(3)
    f=read(IN/'Pproof3.json')
    Y=tr(mat(f['w']))
    for v in Y:assert q(v,G)==289*8
    assert p.Mod(V*U*Y-Y,17)==0
    pts=code(arr(p.lift(p.Mod(U*Y,17))).T)
    L=all_lines(6)
    assert len(L)==(17**6-1)//16 and np.array_equal(code(L),np.arange(len(L)))
    perms=get_perms([arr(b) for _,b in gens])
    good=orbit(perms,pts)
    seen=np.zeros(len(L),np.uint8);seen[good]=1
    reps=np.array([i for i,_ in orbreps(perms,seen)])
    say('P^3',len(pts),'witnesses cover',len(good),'projective points, with',len(reps),'orbits left')
    assert len(reps)==288 and len(good)==53046
    mini=rank3test(arr(B).astype(np.int32),seen,reps,perms)
    assert len(mini)==len(f['extra'])==5
    for a,w in f['extra']:
        mini.remove(a)
        v=col(w)
        assert q(v,G)==289*8
        C=V*tr(mat(a));R=p.Mod(p.matconcat([C,S*C]),17)
        assert R*p.matinverseimage(R,p.Mod(v,17))==p.Mod(v,17)
    assert not mini
    say('All remaining P^3 flags have norm-8 witnesses')
if __name__=='__main__':
    assert __debug__
    p.allocatemem(1500000000,silent=True)
    ranks()
    mixed_case(checkP(2))
    pureP(checkP(3))
