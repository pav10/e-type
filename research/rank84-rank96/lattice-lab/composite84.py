from base import *
from functools import lru_cache
import itertools
p.set_real_precision(100)
@lru_cache(None)
def mf(N,k,c):
 t=time.time()
 M=p.mfinit([N,k,c],4)
 D=int(p.mfdim(M))
 A=p.mfcoefs(M,35)
 mats=[]
 for d in [3,N//3,N]:
    x=p.mfatkininit(M,d);W=x[1];C=x[2]
    say('compute',N,k,c,d,D,'C',float(C.real()),float(C.imag()),'square',str((W**2)[0,0])[:60],len(str(W)),round(time.time()-t,2))
    assert W**2==(W**2)[0,0]*e(D)
    mats.append(A*W)
 return [A]+mats
def choices(q,k,a,s):
 N=3*q
 M=mf(N,k,(q if s%2 else 1))
 n=len(M[0])
 for signs in itertools.product([1,-1],repeat=2):
    m3=p(3)**((a-k)//2)
    mq=p(q)**((s-k+s%2)//2)
    T=[tr(m)*u for m,u in zip(M,[1,signs[0]*m3,signs[1]*mq,(-1)**(k//2)*m3*mq])]
    X=p.Mat([x[i] for x,t in zip(T,[8,8,1,1]) for i in range(t)])
    b=col(([1]+[0]*7)*2+[1,1])
    if p.matrank(p.matconcat([tr(X),b]))>p.matrank(X):continue
    inds=[(j,t) for t in range(1,40) for j in [2,3,0,1] if t>=8 or j>=2]
    Z=p.Mat(list(X)+[T[j][t] for j,t in inds if t<35])
    piv=tuple(int(i)-1 for i in p.matindexrank(Z)[1])
    l=[inds[i-18] for i in piv if i>=18];r=len(l)
    P=p.Mat([Z[i] for i in piv])**-1
    Y=p.Mat([col([b[i] if i<18 else 0 for i in piv])]+list(e(n)[n-r:]))
    res=[tr(Y)*P*t for t in T]
    yield signs,l,res
def report(q,k,a,s):
 say('TEST',q,k,a,s)
 for z,l,R in choices(q,k,a,s):
    bad=[];zero=[]
    for j,t in enumerate(R):
        for h,x in enumerate(t):
            if any(x) and max(x)<=0:
                (bad if x[0] else zero).append((j,h))
    say(z,len(l),l[:4],'FAIL' if bad else 'GO',bad[:5],zero[:5])
    if len(l)<=2 and not bad:say('coefficients',R[0][8],R[1][8],R[2][1],R[3][1])
if __name__=='__main__':
 g=read(OUT/'prime-types84.json')
 for q in [7,5]:
    for r in reversed(g[str(q)]):
        if not int(r):continue
        for s,t in g[str(q)][r]:
            for a in t:
                if a<=int(r)//2:report(q,int(r)//2,a,s)
