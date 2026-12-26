from verification_base import *
import numpy as np
from collections import Counter
from itertools import combinations,product
from functools import lru_cache
from pathlib import Path
def arr(X):return np.array(X.python(),np.int64)
def level():
    p.allocatemem(1000000000,silent=True)
@lru_cache(None)
def catalog():return [*read(IN/'real13even.json'),*read(IN/'real13odd.json')]
def data(i):
    f=catalog()[i]
    G=mat(f['G']);S=2*mat(f['V'])-3
    assert Z((S+1)/2) and S*S==13 and tr(G*S)==G*S
    return G,S
P=13
squares={i*i%P for i in range(1,P)}
def blocks(S):
    out=[]
    for k in range(7):
        nums=Counter(sum(x)%13 for x in combinations(sorted(squares),k))
        assert all(nums[j]==nums[1 if j in squares else 2] for j in range(1,13))
        out.append((-1)**k*(nums[0]*e(16)+nums[1]*(S-1)/2+nums[2]*(-S-1)/2))
    return out[::-1]
def model(G,S):
    Co=blocks(S)
    def rel(j):return 6*e(16) if j==0 else (S-1)/2 if j%13 in squares else (-S-1)/2
    g=p.matconcat([tr(p.matconcat([G*rel(j-i) for i in range(6)])) for j in range(6)])
    W=[p.Mat([e(96)[16*i+j] for j in range(16)]) for i in range(6)]
    Zett=p.matconcat(W[1:]+[-sum(w*v for w,v in zip(W,Co))])
    assert Z(Zett) and Zett**13==e(96)
    for i in range(6,13):W.append(Zett*W[-1])
    tau=p.matconcat([W[(j*4)%13] for j in range(6)])
    assert Z(tau) and gram(tau,g)==gram(Zett,g)==g and tau**6==e(96)
    assert tau*Zett==Zett**4*tau and det(g)==13**40
    return g,tau,Zett
def hyperbolic(H):
    d=len(H)
    if d==0:return p.matrix(0,0)
    h=p.Mod(H,P)
    for k in range(1,d+1):
        a=next((col([1]+list(u)+[0]*(d-k)) for u in product(range(P),repeat=k-1) if q(col([1]+list(u)+[0]*(d-k)),h)==0),None)
        if a is not None:break
    assert a is not None
    c=h*a;t=next(i for i,z in enumerate(c) if z!=0)
    b=e(d)[t]/c[t];b-=a*(q(b,h)/2)
    if d==2:return p.Mat([a,b])
    X=p.matker(tr(p.Mat([h*a,h*b])))
    K=X*hyperbolic(gram(X,h))
    return p.Mat([a]+list(K[:d//2-1])+[b]+list(K[d//2-1:]))
def quotient(G,S):
    W=p.Mod(G*S,13)
    piv=[int(i)-1 for i in p.matindexrank(W)[1]]
    B=p.Mat([e(16)[k] for k in piv]);B*=hyperbolic(gram(B,W))
    H=gram(B,W);R=H*tr(B)*W
    assert R*B==e(8) and R*S==0 and tr(R)*H*R==W
    return p.lift(R),p.lift(H)
@lru_cache(5)
def prep(i):
    M,S=data(i)
    R,H=quotient(M,S)
    g,t,z=model(M,S)
    A=[p.matconcat([R*pow(k,j,13) for k in range(6)]) for j in range(6)]
    return g,t,z,A,H,R
def fold(i,b,s):
    g,t,z,A,H,R=prep(i)
    if b>1:
        V=p.matkerint(t**(6//b)-s)
    else:V=e(96)
    assert len(V)==96//b
    G=gram(V,g)/b
    assert Z(G)
    T=p.qflllgram(G,1)
    V*=T;G=gram(T,G)
    B={}
    for j in range(6):
        X=p.lift(p.Mod(A[j]*V,13))
        if X==0:continue
        assert j%b==(0 if s==1 else b//2)
        B[j]=X
    assert p.matrank(p.Mod(p.matconcat([tr(X) for X in B.values()]),13))==len(B)*8
    return V,G,B,H
def restrict(f,tests):
    V,G,B,H=f
    C=[tr(B[j])*T for j,T in tests.items() if j in B and len(T)]
    if not C:return f
    X=p.matconcat(C)
    K=p.lift(p.matker(p.Mod(tr(X),13)))
    M=p.mathnf(p.matconcat([K,13*e(len(G))]))
    S=gram(M,G)/13
    T=p.qflllgram(S,1)
    return V*M*T,gram(T,S),{j:p.lift(p.Mod(X*M*T,13)) for j,X in B.items()},H
def Utest(i):
    f=fold(i,3,1)
    V,B,A,H=restrict(f,{0:e(8)})
    assert Z(13*B) and p.matdet(B)==1/p(13)**8 and is_even(13*B)
    n,_,R=p.qfminim(13*B,26,2000000)
    assert n==2*len(R)
    Q=arr(R);Y=(Q*(arr(13*B)@Q)).sum(axis=0)
    J=R.python()
    W=Q[:,Y==26]
    Zmat=(arr(A[3])@W)%13
    b=np.array([0]+[pow(j,-1,13) for j in range(1,13)])
    sel=np.flatnonzero(Zmat.any(axis=0))
    Zmat=Zmat[:,sel]
    Zmat=(Zmat*b[Zmat[Zmat.astype(bool).argmax(axis=0),np.arange(len(sel))]])%13
    assert not ((Zmat[:4]*Zmat[4:]).sum(axis=0)%13).any()
    K,I=np.unique(Zmat.T,axis=0,return_index=True)
    return K,W[:,sel[I]],len(W.T)-len(sel),[int(n),len(W.T)],(V,B,A,H)
def test(i):
    a=time.time()
    K,X,z,pair,f=Utest(i)
    say('i',i,'H',pair,z,len(K),round(time.time()-a,3))
    V,B,A,H=restrict(fold(i,2,1),{0:e(8),2:e(8)})
    assert Z(B) and p.matdet(B)==1
    n,_,R=p.qfminim(B,4,100000)
    if n!=2*len(R):say("sample of",2*len(R))
    W=(arr(A[4])@arr(R))%13
    S=((W[:4]*W[4:]).sum(axis=0)%13==0)
    say('T+',n,'zero',sum((W==0).all(axis=0)),'iso',sum(S),'in',round(time.time()-a,2))
if __name__=='__main__':
    level()
    for i in map(int,sys.argv[1:]):test(i)
