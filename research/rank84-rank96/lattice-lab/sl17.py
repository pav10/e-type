"""Construct the faithful cuspidal rational module of SL(2,17) of degree 96."""
from base import *
from itertools import product
import numpy as np
from collections import Counter
P=17
I=(1,0,0,1)
def mul(g,h):
    a,b,c,d=g; x,y,z,w=h
    return ((a*x+b*z)%P,(a*y+b*w)%P,(c*x+d*z)%P,(c*y+d*w)%P)
def power(g,n):return I if n==0 else mul(g,power(g,n-1))
def order(g):
    z=I
    for j in range(1,35):
        z=mul(z,g)
        if z==I:return j
    raise ArithmeticError
def group():
    for a,b,c in product(range(P),repeat=3):
        if a:yield (a,b,c,((1+b*c)*pow(a,-1,P))%P)
        elif (b*c+1)%P==0:
            for d in range(P):yield a,b,c,d
def get(lattice):
    say('rank',len(lattice))
    return lattice
def construct():
    time0=time.time()
    L=list(group());assert len(L)==4896
    orders={x:order(x) for x in L}
    r=next(x for x in L if orders[x]==18)
    D=[power(r,i) for i in range(18)]
    reps=[];idx={}
    for x in L:
        if x in idx:continue
        reps.append(x)
        for i,y in enumerate(D):
            idx[mul(y,x)]=(-1)**i*len(reps)
    n=len(reps);assert n==272
    trace=(D[2][0]+D[2][3])%P
    ops=[]
    for i in [1,3]:
        A=np.zeros((n,n),np.int64)
        if i==1:
            weight={1:16,2:-16,3:1,6:-1,17:-1,34:1}
            use=[(x,weight[orders[x]]) for x in L if orders[x] in weight]
        else:use=[(x,1) for x in L if (x[0]+x[3])%P==trace]
        for j,y in enumerate(reps):
            for x,w in use:
                k=idx[mul(y,x)]
                A[abs(k)-1,j]+=(w if k>0 else -w)
        assert np.array_equal(A,A.T)
        ops.append(A)
    A,U=ops;assert np.array_equal(A@A,102*A) and int(np.trace(A))==102*96
    W=mat(A.tolist())
    R=p.mathnf(W,4)[0]
    assert len(R)==96
    Y=tr(R)*R
    z=p.qflllgram(Y,1);R*=z
    G=gram(z,Y)/p.content(Y)
    piv=[int(i)-1 for i in p.matindexrank(R)[0]]
    def get(T):
        sub=lambda W:mat([mlr for i,mlr in enumerate(ml(W)) if i in piv])
        h=sub(R)**-1*sub(T)
        assert R*h==T
        return h
    perm=[]
    for h in [(0,1,16,0),(1,1,0,1)]:
        x=[idx[mul(y,h)] for y in reps]
        B=p.Mat([e(n)[abs(i)-1]*(1 if i>0 else -1) for i in x])
        perm.append(get(B*R))
    S,T=perm
    rr=get(mat(U.tolist())*R)/(-17)
    assert S**2==-e(96) and T**17==e(96) and gram(S,G)==gram(T,G)==G and Z(S) and Z(T)
    assert rr**3-3*rr+1==0 and tr(rr)*G==G*rr
    assert S*rr==rr*S and T*rr==rr*T
    say('projection lattice',Counter(map(int,p.matsnf(G))),'den rho',p.denominator(rr))
    if not Z(rr):
        H=p.matconcat([e(96),rr,rr**2]);den=p.denominator(H)
        M=p.mathnf(H*den,4)[0]/den
        M*=p.qflllgram(gram(M,G),1)
        S,T,rr=[M**-1*h*M for h in (S,T,rr)]
        G=gram(M,G)
        assert all(Z(g) for g in (S,T,rr))
    content=p.content(p.matconcat([G,G*rr,G*rr**2]))
    G/=content
    say('O_F lattice',p.factor(p.matdet(G)),Counter(map(int,p.matsnf(G))),'diag min',min(int(G[i,i]) for i in range(96)),round(time.time()-time0,1))
    mkout(IN/'sl17.json',dict(G=ml(G),S=ml(S),T=ml(T),rho=ml(rr)))
if __name__=='__main__':construct()
