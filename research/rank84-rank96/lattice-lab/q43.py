"""Rank-28 fixed lattice as a module for a definite quaternion order."""
from e14sample import *
from functools import lru_cache
import numpy as np
BETA=[-4,-3,-4,-3,-3,-3,-3]
BETAINV=[-22,-22,-12,-28,-25,-30,-18]
B0=realop(BETA);C0=realop(BETAINV)
assert det(B0)==7 and B0*C0==7*e(7)
def fops():
    return [dsum(op([int(i%7==k) for i in range(14)]),op([int(i%7==k) for i in range(14)])) for k in range(7)]
def start():
    a=rho[:7]
    h=next(h for h in range(43) if (3+h*h)%43==0)
    w=col([-h]*14)
    G,b,c=frameobj(a,w)
    H=block2(opfast(a*2),opfast(b),opfast(star(b)),opfast(c))
    Star=p.Mat([e(14)[(j+7)%14] for j in range(14)])
    J0=Lam**-1*Star;O=0*Lam
    D=block2(O,J0,-J0,O)*H
    A=dsum(Lam,Lam)
    assert Z(D) and D*D==-3*e(28) and gram(D,G)==3*G
    assert A*D+D*A==0
    assert Z(A**-1*(D-h)) or Z(A**-1*(D+h))
    return G,fops(),A,D
prod7=[mat(ml(realop(BETAINV[j:]+BETAINV[:j]))) for j in range(7)]
def lincomb(H,v):return sum(x*s for x,s in zip(H,v) if s)
def prep(G,F,A,D,L=None):
    if L is None:L=p.qflllgram(G,1)
    H=gram(L,G)
    Li=L**-1
    return H,[tr(L)*(G*B)*L for B in F],Li*A*L,Li*D*L
def recover(Q,F,A,D):
    inv=Q**-1
    return Q,[inv*f for f in F],A,D
def roots(g):
    L=p.qflllgram(g,1);G=gram(L,g)
    a,m,v=p.qfminim(G,28,18000)
    assert a==2*len(v)
    W=L*v
    return W
def an(x):return np.array(ml(x),np.int64)
def kernel7(H,A):
    S=p.Mod(H,7)
    piv=[int(i)-1 for i in p.matindexrank(S)[1]];assert len(piv)==4
    E=p.Mat([e(28)[i] for i in piv])
    B=tr(E)*S*E
    P=B**-1*tr(E)*S
    R=P*A*E;assert R*P==P*A
    x=next(v for v in list(e(4))+[e(4)[i]+e(4)[j] for i in range(4) for j in range(i)] if tr(v)*B*v!=0)
    y0=p.matker(p.Mat([B*x,B*R*x]).mattranspose())
    y=next(v for v in [y0[0],y0[1],y0[0]+y0[1]] if tr(v)*B*v!=0)
    # Coordinates in the orthogonal decomposition x,lambda*x ; y,lambda*y.
    T=p.Mat([x,R*x,y,R*y])
    h=gram(T,B)
    assert h==p.matdiagonal(p.matdiagonal(h)) if False else True
    a,b,c,d=[int(h[j,j]) for j in range(4)]
    assert a*b*c*d%7 and (a*d-b*c)%7==0
    q=b*pow(a,-1,7)%7
    Z=an(p.lift(T**-1*P))
    r=[]
    for i in range(7):
        for j in range(7):
            if (a+c*i*i+d*j*j)%7==0:
                # span of x + i*y + j*lambda*y and its product by lambda
                M=np.array([[i,-q*j],[j,i]])
                X=(Z[2:]-M@Z[:2])%7
                r.append(X)
    assert len(r)==8
    return r
def step(v,idx=0,detail=0):
    G,F,A,D=v
    mu=prod7[idx]
    H=lincomb(F,BETAINV[idx:]+BETAINV[:idx])
    t=time.perf_counter()
    W=roots(H);t1=time.perf_counter()
    B=an(H)
    u=an(W)
    norms=(u*(B@u)).sum(axis=0)
    valid=np.flatnonzero(norms%14==0)
    X=u[:,valid]
    assert all(k in (14,28) for k in norms[valid])
    sub=kernel7(H,A);t2=time.perf_counter()
    flag=np.asarray(sub)@X%7
    M=np.all(flag==0,axis=1)
    assert set(M.sum(axis=0))<={1,8}
    # Real norm vectors of short elements. Seven integral coordinates.
    f=np.asarray(list(map(an,F)),np.int64)
    Z=(f@X*X).sum(axis=1)
    Z=an(tr(mu))@Z
    assert not np.any(Z%14)
    Z//=14
    assert np.all(-Z.sum(axis=0)==norms[valid]//14)
    t3=time.perf_counter()
    if detail:say('all',len(W),'roots',len(valid),'neighbours',M.sum(axis=1).tolist(),'seconds',round(t1-t,4),round(t2-t1,4),round(t3-t2,4))
    return H,sub,[Z[:,ids] for ids in M]
def child(v,H,sub,idx=0):
    G,F,A,D=v
    V=p.lift(p.matker(p.Mod(mat(sub.tolist()),7)))
    X=p.mathnf(p.matconcat([V,7*e(28)]),4)[0]
    assert det(X)==49
    B=gram(X,H)/7
    assert Z(B) and det(B)==3**14
    X*=p.qflllgram(B,1)
    Y=X**-1;Q=gram(X,H)/7
    f=[gram(X,lincomb(F,z))/7 for z in prod7[idx]]
    B=Y*A*X;C=Y*D*X
    assert Z(B) and Z(C) and -sum(f)==Q
    return Q,f,B,C
def bench(iters):
    v=prep(*start())
    t0=time.perf_counter();s1=0;s2=0
    rng=random.Random(421)
    for j in range(iters):
        idx=rng.randrange(7);t=time.perf_counter()
        H,L,Z=step(v,idx,j<8)
        dt=time.perf_counter()-t
        i=rng.randrange(8);s1+=dt
        t=time.perf_counter()
        v=child(v,H,L[i],idx)
        s2+=time.perf_counter()-t
        assert p.qfminim(v[0],4,0)[0]==2*Z[i].shape[1]
    say('per step',round(s1/iters,6),round(s2/iters,6),'total',time.perf_counter()-t0)
if __name__=='__main__':bench(int(sys.argv[1]))
