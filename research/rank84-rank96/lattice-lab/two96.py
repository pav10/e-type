from base import *
from functools import lru_cache
from math import isqrt
def mul(a,b):
 n=len(a)
 return [sum(a[i]*b[j-i] for i in range(j+1)) for j in range(n)]
def powers(a,b):
 x=[[1]+[0]*(len(a)-1)]
 for i in range(b):x.append(mul(x[-1],a))
 return x
def zeros(n):return [0]*n
@lru_cache(None)
def precomp(T):
 X=powers([(1 if not i else 2)*int(isqrt(i)**2==i) for i in range(T)],80)
 Y=powers([int(isqrt(4*i+1)**2==4*i+1) for i in range(T)],80)
 Z=powers([(-1)**i*v for i,v in enumerate(X[1])],80)
 return X,Y,Z
@lru_cache(None)
def forms(r,T=24):
 X,Y,Z=precomp(T)
 C=[];D=[];E=[]
 for j in range(r//4+1):
    m=r-4*j
    C.append(col(([0]*j+mul(X[m],Y[4*j]))[:T]))
    D.append(col(mul(X[m],Z[4*j]))/16**j)
    E.append(col(([0]*(m//4)+mul(Y[m],X[4*j]))[:T])*p(2)**(m-4*j))
 return [tr(p.Mat(t)) for t in (C,D,E)]
def tests(r,s,eta,T=24):
 # eta=0 if even dual, else lower bound on 4q-order of shadow
 C,D,E=forms(r,T);D*=p(2)**((s-r)//2)
 eq=[(C[i],int(not i)) for i in range(5)]+[(D[i],int(not i)) for i in range(5)]
 if not eta:
    if r%4:return None
    eq+=[(D[i],0) for i in range(1,T,2)]+[(E[i]-C[i],0) for i in range(T)]
 else:
    eq+=[(E[i],0) for i in range(T) if 4*i+r%4<eta]
 if s==r:eq+=[(D[i]-C[i],0) for i in range(T)]
 A=tr(p.Mat([a for a,b in eq]));b=col([b for a,b in eq])
 u=p.matinverseimage(A,b)
 if not len(u):return None
 U=p.matconcat([u,p.matker(A)])
 V=[tr(U)*Y for Y in [C,D,E]]
 cond=[]
 for j,W in enumerate([V[0],V[1],V[2],V[0]-V[1]]):
    for i,w in enumerate(W):
        if len(w)==1 and w[0]<0:return None
        if w!=0:cond.append((j,i,w))
 if eta:
    for i in range(T):
        idx=4*i+r%4
        if idx>=T:break
        cond.append((4,idx,V[1][idx]-V[2][i]))
 if any(len(w)==1 and w[0]<0 for j,i,w in cond):return None
 return V,cond
def ranges(r,s,eta):
 z=tests(r,s,eta)
 if z is None:return None
 V,cond=z
 n=len(V[0][0])-1
 if n==0:
    if not all(Z(W) for W in V):return None
    if not all(all(not (int(x)%2) for x in list(tr(W)[0])[1:]) for W in V):return None
 if n==1:
    lo,hi=None,None
    for j,i,w in cond:
        a,b=w
        if b>0:lo=(-a/b if lo is None else max(lo,-a/b))
        elif b<0:hi=(-a/b if hi is None else min(hi,-a/b))
        elif a<0:return None
    if lo!=None and hi!=None and lo>hi:return None
 return n
def screen():
 for r in range(28,49):
    out=[]
    for s in range(max(0,r-32),r+1,2):
        pair=[]
        for a in (0,5):
            x=ranges(r,s,a)
            if x is None:continue
            y=ranges(96-r,s,a)
            if y is None:continue
            if not a:pair.append(('even',x,y))
            else:
                for h in range(5,16):
                    if ranges(r,s,h) is not None and ranges(96-r,s,20-h) is not None:
                        pair.append((h,x,y));break
        if pair:out.append((s,pair))
    say(r,out)
if __name__=='__main__':screen()
