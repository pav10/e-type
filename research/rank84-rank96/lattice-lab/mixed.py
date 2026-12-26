from Pplanes import *
def hommod(A0,B0,l=3):
    n=len(A0[0]);m=len(B0[0])
    A,B=[[p.Mod(x,l)for x in L]for L in [A0,B0]]
    for v in list(e(n))+[col([random.randrange(l)for i in range(n)])for _ in range(20)]:
        C=[p.Mod(v,l)];W=[p.Mod(e(m),l)]
        for x,y in zip(C,W):
            if len(C)==n:break
            for a,b in zip(A,B):
                if p.matrank(p.Mat(C+[a*x]))==len(C)+1:
                    C.append(a*x);W.append(b*y)
        if len(C)==n:break
    assert len(C)==n
    I=p.Mat(C)**-1
    X=p.Mod(e(m),l)
    for a,b in zip(A,B):
        E=I*a*p.Mat(C)
        for j,w in enumerate(W):
            Z=(b*w-sum(k*h for k,h in zip(E[j],W) if k))*X
            if Z==0:continue
            X*=p.matker(Z)
    maps=[p.Mat([h*y for h in W])*I for y in X]
    assert all(u*a==b*u for a,b in zip(A,B) for u in maps)
    return list(map(p.lift,maps))
def anti(A,B,maps):
    m=arr(A)%3;h=arr(B)%3
    X=np.array([arr(M)%3 for M in maps])
    assert len(X)==8
    C=np.array(list(product(range(3),repeat=len(X))),np.int32)
    # use the 8 x 8 coefficient forms a few entries at a time
    W=np.vstack([X.transpose(1,0,2).reshape(-1,len(m))]) if False else 0
    for i in range(len(m)):
        M=X[:,:,i]@h
        for j in range(i,len(m)):
            U=M@X[:,:,j].T%3
            v=(((C@U)*C).sum(axis=1)+m[i,j])%3
            C=C[v==0]
            if len(C)<=720:break
        if len(C)<=720:break
    Q=C@X.reshape(len(X),-1)%3;Y=Q.reshape(-1,len(m),len(m))
    Y=Y[~np.any((Y.transpose(0,2,1)@h@Y+m)%3,axis=(1,2))]
    return Y
def red(A,V):
    W=p.Mod(V,3)
    Y=p.matinverseimage(W,A*W)
    assert W*Y==A*W
    return p.lift(Y)
@lru_cache(1)
def mixed():
    G,S,T,V,D,B,W=rad(2)
    H,J,K,O,H0,R=structure('Q')
    E=p.lift(p.matker(p.Mod(G,3)))
    assert len(E)==32
    A=gram(E,G)/3
    assert Z(A) and det(A)%3
    return G,S,T,H,J,K,E,A
def acting():
    G,S,T,H,J,K,E,A=mixed()
    P=autos(2)
    return [arr(red(a,E)) for a,b in P],[arr(b)for a,b in P]
def find():
    G,S,T,H,J,K,E,A=mixed()
    maps=hommod([red(S,E),red(T,E)],[J,K])
    Y=anti(A,H,maps)
    say('hom dim',len(maps),'antis',len(Y))
    a,b=acting()
    seen={};todo=[(np.eye(32,dtype=np.int64),np.eye(4,dtype=np.int64))]
    for x,z in todo:
        for g,h in zip(a,b):
            j=g@x%3
            if j.tobytes() in seen:continue
            t=h@z%17
            seen[j.tobytes()]=t
            todo.append((j,t))
    say('gens',len(a),'acting on 3',len(seen),'on 17',len(set(t.tobytes() for t in seen.values())))
    assert len(Y)==len(seen)==720
    F=mat(Y[0].tolist())
    mkout(IN/'mixed3.json',ml(F))
    X=p.Mat([col(list(v)+list(w))for v,w in zip(E,F)])
    L0=dsum(G,3*H)
    U=p.mathnf(p.matconcat([3*e(96),X]))/3
    M=gram(U,L0)
    assert is_even(M) and det(M)==17**8
    P=[U**-1*dsum(x,y)*U for x,y in [(S,J),(T,K)]]
    assert all(Z(a)for a in P)
    Z0,V=fixed(M,*P)
    say('fixed3',len(V),p.factor(det(Z0)),mv(Z0))
    if mv(Z0)<=8:
        w=U*V*p.qfminim(Z0,None,1)[2][0]*3
        say('witness',q(w,L0)/9)
        mkout(IN/'mixedw.json',list(map(int,w)))
if __name__=='__main__':
    p.allocatemem(1200000000,silent=True)
    find()
