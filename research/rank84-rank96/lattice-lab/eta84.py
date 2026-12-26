"""Squarefree eta-quotient bases and partial Fricke transforms for rank 84."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import gcd
def orders(M):
    for i in range(M+1):
        for j in range(M-i+1):
            for k in range(M-i-j+1):
                yield [i,j,k,M-i-j-k]
@lru_cache(None)
def eta_basis(p,k,a,s):
    div=[1,3,p,3*p];den=(p*p-1)*8
    h=[1,-3,-p,3*p]
    t,u=divmod(k*(p+1),3);assert u==0
    B=[]
    for v in orders(t):
        r=[24*sum(x*h[j^i] for i,x in enumerate(v)) for j in range(4)]
        if any(x%den for x in r):continue
        r=tuple(x//den for x in r)
        if (r[1]+r[3]-a)%2 or (r[2]+r[3]-s)%2:continue
        assert 2*k==sum(r)
        assert [sum(r[i]*div[i^j] for i in range(4)) for j in range(4)]==[24*x for x in v]
        B.append((r,tuple(v)))
    return B
@lru_cache(None)
def eta(p,r,n):
    div=[1,3,p,3*p]
    h=sum(i*x for i,x in zip(div,r))//24
    t=[0]*h+[1]+[0]*n
    for i in range(1,n-h):
        e=sum(x for j,x in zip(div,r) if i%j==0)
        for _ in range(abs(e)):
            for j in (range(n-1,i+h-1,-1) if e>0 else range(i+h,n)):
                t[j]+=(-1 if e>0 else 1)*t[j-i]
    return t[:n]
@lru_cache(None)
def phase(p,d,v):
    # power of exp(pi*i) in eta(v z) at W_d
    N=3*p;g=gcd(d,v);j=d*v//(g*g)
    A=1;D=pow(d,-1,N//d)
    a,c,b=g*A,N//(g*j),d*D//g
    assert gcd(c,b)==1
    return Q(a+b,12*c)-sum((Q(i,c)-Q(1,2))*(Q(i*b%c,c)-Q(1,2)) for i in range(1,c))-Q(1,4)
@lru_cache(None)
def theta_imgs(p,k,a,s,r,n):
    div=[1,3,p,3*p];out=[]
    for j,d in enumerate(div):
        if not j:out.append(eta(p,r,n));continue
        m=sum(phase(p,d,v)*x for v,x in zip(div,r))
        assert m.denominator==1,(p,k,a,s,r,d,m)
        t=Q((-1)**(int(m)%2))
        for h,z in [(3,a),(p,s)]:
            if d%h:continue
            e=z-sum(x for v,x in zip(div,r) if v%h==0)
            assert e%2==0
            t*=Q(h)**(e//2)
        out.append([t*x for x in eta(p,tuple(r[i^j] for i in range(4)),n)])
    return out
def reduce_add(rows,x):
    r=list(map(Q,x))
    for i,u in sorted(rows.items()):
        if r[i]:
            t=r[i]
            r=[v-t*w for v,w in zip(r,u)]
    j=next((i for i,v in enumerate(r) if v),None)
    if j is None:return False
    r=[v/r[j] for v in r]
    for i,u in rows.items():
        if u[j]:rows[i]=[x-u[j]*y for x,y in zip(u,r)]
    rows[j]=r
    return True
def dim(p,k,s):
    if p==5:return 2*k
    assert p==7 and not s%2 and k%3==0
    return 8*k//3
@lru_cache(None)
def independent(p,k,a,s):
    b=eta_basis(p,k,a,s)
    d=dim(p,k,s);ans=[];rows={};n=d+1
    for r,v in sorted(b,key=lambda z:(z[1][0],sum(abs(x) for x in z[0]))):
        if reduce_add(rows,eta(p,r,n)):ans.append(r)
        if len(ans)==d:break
    return ans
if __name__=='__main__':
 for p,k,a,s in [(7,6,6,10),(5,6,6,10),(5,8,6,13),(5,10,10,12),(5,12,10,15),(5,14,14,14),(5,18,18,12)]:
    b=eta_basis(p,k,a,s)
    u=independent(p,k,a,s)
    print(p,k,'eta',len(b),'ord',len(set(v[0] for r,v in b)),'dim',len(u),dim(p,k,s))
    for r in u:theta_imgs(p,k,a,s,r,10)
@lru_cache(None)
def reducer(p,k,a,s,n=21):
    # The signs of the constant terms at 3 and p are left open here
    # to admit either possible local Gauss sum.
    h=independent(p,k,a,s)
    assert len(h)==dim(p,k,s)
    lock=[(l,j) for l in range(4) for j in range(8 if l<2 else 1)]
    free=[(l,j) for j in range(1,n) for l in [2,3,0,1] if j>=(8 if l<2 else 1)]
    order=lock+free
    rows={}
    for r in h:
        w=theta_imgs(p,k,a,s,r,n)
        assert reduce_add(rows,[w[l][j] for l,j in order])
    return rows,order
def cases(p,k,a,s,n=21):
    rows,order=reducer(p,k,a,s,n)
    for u,v in product([1,-1],repeat=2):
        signs=[1,u,v,(-1)**(k//2)]
        first=lambda i: signs[order[i][0]] if order[i][1]==0 else 0
        L=[i for i in rows if i<18 and first(i)]
        U=sorted(i for i in rows if i>=18)
        if any(sum(first(i)*rows[i][j] for i in L)!=first(j) for j in range(18)):continue
        A=[[None]*n for j in range(4)]
        for j,(c,t) in enumerate(order):
            A[c][t]=[signs[c]*sum(first(i)*rows[i][j] for i in L)]+[signs[c]*signs[order[i][0]]*rows[i][j] for i in U]
        yield (u,v),[order[i] for i in U],A
def allcases():
    yield 7,6,6,10
    yield 7,6,6,12
    for k,a,s in [(6,6,10),(6,6,12),(8,6,13),(8,6,15),(10,10,12),(10,10,14),(10,6,16),(10,10,16),(12,10,15),(14,14,14),(18,18,12)]:
        yield 5,k,a,s
def report():
    for L in allcases():
        print('TEST',*L,flush=True)
        for z,l,R in cases(*L):
            bad=[];zero=[]
            for j,t in enumerate(R):
                for h,x in enumerate(t):
                    if any(x) and max(x)<=0:
                        (bad if x[0] else zero).append((j,h))
            print(z,len(l),l[:3],'FAIL' if bad else 'GO',bad[:5],zero[:5])
            if len(l)<=4:
                for j,h in [(0,8),(1,8),(2,1),(3,1)]:print(j,h,*R[j][h])
