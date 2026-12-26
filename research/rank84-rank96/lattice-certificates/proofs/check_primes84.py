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
    d=dim(p,k,s);ans=[];rows={}
    for r,o in sorted(eta_basis(p,k,a,s),key=lambda z:sum(abs(y) for y in z[0])):
        if reduce_add(rows,eta(p,r,d+1)):ans.append(r)
        if len(ans)==d:break
    assert len(ans)==d
    return ans
@lru_cache(None)
def reducer(p,k,a,s,n,orders):
    # The signs of the constant terms at 3 and p are left open here
    # to admit either possible local Gauss sum.
    h=independent(p,k,a,s)
    assert len(h)==dim(p,k,s)
    lock=[(l,j) for l in range(4) for j in range(orders[l])]
    free=[(l,j) for j in range(1,n) for l in [2,3,0,1] if j>=orders[l]]
    order=lock+free
    rows={}
    for r in h:
        w=theta_imgs(p,k,a,s,r,n)
        assert reduce_add(rows,[w[l][j] for l,j in order])
    return rows,order
def cases(p,k,a,s,n,orders):
    rows,order=reducer(p,k,a,s,n,orders)
    for u,v in product([1,-1],repeat=2):
        signs=[1,u,v,(-1)**(k//2)]
        first=lambda i: signs[order[i][0]] if order[i][1]==0 else 0
        L=[i for i in rows if i<sum(orders) and first(i)]
        U=sorted(i for i in rows if i>=sum(orders))
        if any(sum(first(i)*rows[i][j] for i in L)!=first(j) for j in range(sum(orders))):continue
        A=[[None]*n for j in range(4)]
        for j,(c,t) in enumerate(order):
            A[c][t]=[signs[c]*sum(first(i)*rows[i][j] for i in L)]+[signs[c]*signs[order[i][0]]*rows[i][j] for i in U]
        yield (u,v),[order[i] for i in U],A
def small_test():
    from check_fixed import possibilities
    for p in range(5,86):
        if any(p%j==0 for j in range(2,p)):continue
        options=possibilities(p)
        if p==5:continue
        assert options=={7:[(12,10,6),(12,12,0),(12,12,6),(12,12,12),(0,0,0)],
                         11:[(4,4,2)],43:[(0,0,0)]}.get(p,[]),(p,options)
    Y=list(cases(7,6,6,10,20,(8,8,1,1)))
    assert len(Y)==1 and Y[0][2][2][1]==[-6]
    print('p=7 rank 12, s=10, coefficient at norm 2 in 7-partial dual is -6')
    return sorted(set((r,s,min(a,r-a)) for r,s,a in possibilities(5)))
def count16():
    from check_theta96 import prod,eta
    n=9;A=[0]*n
    for x,y in product(range(-10,11),repeat=2):
        u=x*x+x*y+y*y
        if u<n:A[u]+=1
    D=eta(6,6,3,n)
    f=prod([(A,42)],n)
    for i in range(1,8):
        v=prod([(A,42-6*i),(D,i)],n)
        f=[x-f[i]*y for x,y in zip(f,v)]
    assert f[1:8]==[0]*7 and f[8]==119421161244 and f[8]%5==4
def check():
    assert __debug__
    count16()
    options=small_test()
    print('p=5 fixed rank, glue exponent and smaller 3-exponent',options,flush=True)
    assert [(r,s,a) for r,s,a in options if r>=36]==[(36,12,18)]
    final=[]
    for r,s,a in options:
        if r==36:continue
        if r==s:
            assert 16%5
            continue
        for z,U,A in cases(5,r//2,a,s,22,(8,8,2,2)):
            bad=[(i,j) for i,B in enumerate(A) for j,v in enumerate(B) if v[0]<0 and max(v)<=0]
            if bad:continue
            final.append((r,s,a,z))
            if r==28:
                v=[x+y for x,y in zip(A[2][6],A[3][6])]
                assert v==[0,-351,-351,-104,-104,-27,-27,-6,-6]
                assert U==[(i,j) for j in range(2,6) for i in (2,3)]
                low=[x[0] for x in A[0][9:16:2]]
                assert low==[38976,4826304,41840064,273732480]
                assert sum(low)==320437824>2**28+2**14
                print('p=5 rank 28, odd indices',sum(low),'exceed',2**28+2**14)
    assert final==[(28,14,14,(1,-1))],final
    X=list(cases(5,24,24,12,25,(8,8,16,16)))
    assert len(X)==1
    z,U,A=X[0]
    assert z==(-1,-1) and U==[(0,8)]
    assert A[2][16]==[75113226,-1] and A[3][16]==[-78628278,1]
    assert A[2][16][0]+A[3][16][0]==-3515052
    print('p=5 rank 36, sum at norm 32 in moving partial duals is -3515052')
if __name__=='__main__':check()
