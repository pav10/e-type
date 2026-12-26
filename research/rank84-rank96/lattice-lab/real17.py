"""Degree-two real descent for 17:8 in rank 96."""
from base import *
from collections import Counter
from itertools import product,combinations
from functools import lru_cache
import numpy as np
def pairs():
    for line in (IN/'roots17.txt').read_text().splitlines():
        code,k,spin,*x=map(int,line.split())
        Z=np.zeros((12,12),np.int64)
        Z[np.triu_indices(12)]=x
        Z=Z+Z.T-np.diag(Z.diagonal())
        if spin:Z[0,:]*=-1;Z[:,0]*=-1
        S=mat(Z.tolist())/2
        assert S==tr(S) and S**2==17*e(12)
        yield S
@lru_cache(None)
def d12():
    I=e(12)
    A=p.Mat([col([1]*12)/2]+[I[i]-I[i+1] for i in range(1,11)]+[I[10]+I[11]])
    assert abs(p.matdet(A))==1
    return A,tr(A)*A
def symm():
    cases=[];reduction=[];autom=[]
    A,G=d12()
    for j,S in enumerate(pairs()):
        J=A**-1*S*A
        assert Z((J+1)/2) and tr(J)*G==G*J
        for i,z in enumerate(cases):
            for s in [1,-1]:
                T=p.qfisom([G,G*z],[G,s*G*J])
                if T!=0:
                    if gram(T,G)!=G or z*T!=s*T*J:T=T**-1
                    assert gram(T,G)==G and abs(det(T))==1 and z*T==s*T*J
                    reduction.append([i,s,ml(T)])
                    break
            else:continue
            break
        else:
            reduction.append([len(cases),1,ml(e(12))])
            cases.append(J)
            order,gs=p.qfauto([G,G*J])
            T=p.qfisom([G,G*J],[G,-G*J])
            ext=T!=0;gens=list(gs)+([T] if ext else [])
            say('new',len(cases)-1,order,'semilinear',ext)
            autom.append([int(order),[ml(h) for h in gens]])
    say('types',len(cases),Counter(z[0] for z in reduction))
    mkout(IN/'real17.json',dict(G=ml(G),S=list(map(ml,cases)),reduction=reduction,aut=autom))
squares={k*k%17 for k in range(1,17)}
def blocks(T):
    # coefficient of product(x-zeta^j,j in nonzero squares)
    out=[]
    for k in range(9):
        nums=Counter(sum(x)%17 for x in combinations(sorted(squares),k))
        assert all(nums[j]==nums[1 if j in squares else 3] for j in range(1,17))
        out.append((-1)**k*(nums[0]*e(12)+nums[1]*(T-1)/2+nums[3]*(-T-1)/2))
    return out[::-1]
def model(S):
    A,G=d12()
    Co=blocks(S)
    mats=[e(12),0*e(12)]
    def rel(j):return 8*e(12) if j==0 else (S-1)/2 if j%17 in squares else (-S-1)/2
    def cat(bs):return p.matconcat([p.Mat([col(list(x) for x in [])])]) if False else p.Mat([col([x for i in range(8) for x in bs[i][j][k]]) for j in range(8) for k in range(12)])
    g=cat([[G*rel(j-i) for j in range(8)] for i in range(8)])
    W=[p.Mat([e(96)[12*i+j] for j in range(12)]) for i in range(8)]
    Zett=p.matconcat(W[1:]+[-sum(w*v for w,v in zip(W,Co))])
    assert Z(Zett) and Zett**17==e(96)
    for i in range(8,17):W.append(Zett*W[-1])
    tau=p.matconcat([W[(j*9)%17] for j in range(8)])
    assert Z(tau) and gram(tau,g)==gram(Zett,g)==g and tau**8==e(96)
    assert tau*Zett==Zett**9*tau and det(g)==17**42
    return g,tau
def quotient(G,S):
    W=p.Mod(G*S,17)
    piv=[int(i)-1 for i in p.matindexrank(W)[1]]
    B=p.Mat([e(12)[k] for k in piv]);H=gram(B,W);R=H**-1*tr(B)*W
    assert R*B==e(6) and R*S==0 and tr(R)*H*R==W
    return p.lift(R),p.lift(H)
if __name__=='__main__':
    symm()
    j=read(IN/'real17.json')
    for s in j['S']:
        S=mat(s);R,H=quotient(mat(j['G']),S)
        say('disc',det(H)%17,'split',det(H)%17 in squares)
        g,t=model(S)
        for k in [1,2,4]:
            B=p.matkerint(t**k-1)
            say('fixed',len(B),det(gram(B,g)/(8//k)))
