from base import *
from fractions import Fraction as Q
from functools import lru_cache
from proofs.check_theta96 import eta,mul
from math import comb
@lru_cache(None)
def component(k,n):
    A=eta(3,-1,3,n);B=[0]+[1]+[0]*(n-2)
    # eta(9z)^3/eta(3z) = q prod(1-q^(9i))^3/(1-q^(3i))
    for i in range(3,n,3):
        for j in range(i,n):B[j]+=B[j-i]
        if not i%9:
            for l in range(3):
                for j in range(n-1,i-1,-1):B[j]-=B[j-i]
    C=[[1]+[0]*(n-1)];D=[C[0]]
    for i in range(k):C.append(mul(C[-1],A));D.append(mul(D[-1],B))
    return p.Mat([col(mul(C[k-j],D[j])) for j in range(k+1)])
@lru_cache(None)
def subspace(k,t,m,n):
    Y=component(k,n)
    U=p.Mat([Y[k-j]*p(3)**((t+k)//2-3*j) for j in range(k+1)])
    assert (t+k)%2==0
    C,D=tr(Y),tr(U)
    eq=[(C[i],int(not i)) for i in range(8)]+[(D[i],int(not i)) for i in range(m)]
    X=tr(p.Mat([v for v,a in eq]));b=col([a for v,a in eq])
    y=p.matinverseimage(X,b)
    if not len(y):return
    K=p.matker(X)
    free=[]
    for g,j in ((D,m),(C,8)):
        if not len(K):break
        for i in range(j,n):
            if (tr(K)*g[i])==0:continue
            free.append(g[i])
            K=K*p.matker(p.Mat(tr(g[i])*K))
            if not len(K):break
    A=tr(p.matconcat([tr(X),p.Mat(free)])) if free else X
    out=p.matinverseimage(A,p.matconcat([p.mattranspose(p.matconcat([tr(b),p.matrix(1,len(free))])),p.Mat([col([0]*len(b)+list(v)) for v in e(len(free))])] if free else [b]))
    if out.type()!='t_MAT':out=p.Mat([out])
    assert len(out)==1+len(free)
    S,T=tr(out)*C,tr(out)*D
    for g in [S,T]:
        for v in g:
            if v[0]<0 and max(v)<=0:return
            if len(v)==1 and v[0]!=1 and v[0]%2:return
    return S,T
def pair(k,t,u,m,n=30):
    x=subspace(k,t,m,n)
    if x is None:return
    y=subspace(k,u,m,n)
    if y is None:return
    Q0=len(x[0][0])-1
    V0=len(y[0][0])-1
    def cat(x,y):return col([x[0]-y[0]]+list(x[1:])+list((-y)[1:]))
    C=[]
    for j in range(n):
        C+=[cat(x[0][j],0*y[0][j]),cat(0*x[0][j],-y[0][j]),cat(x[1][j],0*y[0][j]),cat(0*x[0][j],-y[1][j])]
        if m==8:
            for v in (cat(x[0][j],y[1][j]),-cat(x[1][j],y[0][j])):
                C.append(v)
                if t+u==4*k:C.append(-v)
        elif 3*j<n:
            C.append(cat(x[0][3*j],y[1][j]))
            C.append(-cat(x[1][j],y[0][3*j]))
    if any(v[0]<0 and max(v)<=0 for v in C):return
    return Q0,V0,C
def go():
    A=read(OUT/'prime-types84.json')['3']
    for r0 in A:
        r=int(r0)
        if not r:continue
        z=84-r;out=[]
        for s,l in A[r0]:
            for a in l:
                if a>r//2:continue
                y=pair(r//2,s+a,s+r-a,3)
                if y is None:continue
                x=pair(z//2,s+42-a,s+42-r+a,8)
                if x is not None:out.append((s,a))
        say(r,len(out),out)
if __name__=='__main__':go()
