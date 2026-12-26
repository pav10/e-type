"""Fricke and shadow tests for rank 96, using exact rational power series.
Fourier variable exp(2 pi i z) except in the shadow calculation.
"""
from fractions import Fraction as Q
from math import isqrt
from functools import lru_cache
def mul(x,y):
    n=len(x)
    return [sum(x[i]*y[j-i] for i in range(j+1)) for j in range(n)]
def prod(factors,n):
    z=[1]+[0]*(n-1)
    for x,e in factors:
        for _ in range(e):z=mul(z,x)
    return z
def odd():
    n=12
    v=[int(isqrt(i)**2==i)*(2 if i else 1) for i in range(n)]
    w=[x*(-1)**i for i,x in enumerate(v)]
    e=[w[i//2] if i%2==0 else 0 for i in range(n)]
    t=[int(isqrt(4*i+1)**2==4*i+1) for i in range(n)]
    delta=[0]+prod([(w,4),(t,4)],n)[:-1]
    A=[];B=[]
    for j in range(13):
        A.append(prod([(v,96-8*j),(delta,j)],n))
        B.append(([0]*(24-2*j)+prod([(t,96-8*j),(e,8*j)],n))[:n])
    a=[1]
    for j in range(1,10):a.append(-sum(A[i][j]*a[i] for i in range(j)))
    assert a[9]==-1992294400
    vals=[]
    for b2,b4 in [(0,0),(2,0),(0,2)]:
        b=[(-1)**i*x*Q(2)**(96-12*i) for i,x in enumerate(a)] +[b4-b2*B[11][4],b2,0]
        shadow=[sum(x*B[i][j] for i,x in enumerate(b)) for j in range(9)]
        assert shadow[:6]==[0,0,b2,0,b4,0]
        vals.append(shadow[8])
    assert vals==[-50145600,-48238912,-50125200]
    print('odd rank 96, shadow coefficients at norm 8',list(map(int,vals)))
def dim(p,k,s):
    def character(x):return 1 if s%2==0 or pow(x,(p-1)//2,p)==1 else -1
    n=1+Q((k-1)*(p+1),12)
    n+=Q([1,0,-1,0][k%4],4)*sum(character(x) for x in range(p) if (x*x+1)%p==0)
    n+=Q([1,0,-1][k%3],3)*sum(character(x) for x in range(p) if (x*x+x+1)%p==0)
    assert n.denominator==1
    return int(n)
def eta(a,b,p,n):
    h=(a+b*p)//24;assert 24*h==a+b*p and h>=0
    t=[0]*h+[1]+[0]*n
    for i in range(1,n):
        e=a+(b if i%p==0 else 0)
        for _ in range(abs(e)):
            for j in (range(n-1,i-1,-1) if e>0 else range(i,n)):
                t[j]+=(-1 if e>0 else 1)*t[j-i]
    return t[:n]
@lru_cache(None)
def generators(p,k,n):
    gens=[]
    for w,v in [(4,240),(6,-504)]:
        f=[1]+[v*sum(d**(w-1) for d in range(1,i+1) if i%d==0) for i in range(1,n)]
        g=[f[i//p] if i%p==0 else 0 for i in range(n)]
        s=(-1)**(w//2)
        gens.extend([(w,0,w,s,f,g),(w,0,-w,s,g,f)])
    for w in range(1,k+1):
        for a in range(-2*w,4*w+1):
            b=2*w-a
            if (a+b*p)%24 or (b+a*p)%24 or min(a+p*b,b+p*a)<0:continue
            gens.append((w,b%2,a-w,1,eta(a,b,p,n),eta(b,a,p,n)))
    if p in (7,11):
        t=[0]*n
        for x in range(-2*n,2*n+1):
            for y in range(-2*n,2*n+1):
                h=x*x+x*y+(p+1)//4*y*y
                if h<n:t[h]+=1
        gens.insert(0,(1,1,0,1,t,t))
    return sorted(gens,key=lambda g:g[0])
def series(p,k,s,n):
    gens=generators(p,k,n)
    def gen(j,w,t,u,eps,F,G):
        if w==0:
            if t%2==s%2:
                assert (s-k+u)%2==0
                yield F,[eps*Q(p)**((s-k+u)//2)*v for v in G]
            return
        for i in range(j,len(gens)):
            r,b,v,sign,f,g=gens[i]
            if r>w:break
            yield from gen(i,w-r,t+b,u+v,eps*sign,mul(F,f),mul(G,g))
    y=[1]+[0]*(n-1)
    yield from gen(0,k,0,0,1,y,y)
def linear(p,k,s,n=12):
    d=dim(p,k,s)
    # Put theta coefficients 0..4 first, then the first d-5 dual coefficients.
    rows={}
    for F,G in series(p,k,s,n):
        r=list(map(Q,F[:5]+G[:d-5]+F+G))
        for i,u in sorted(rows.items()):
            if r[i]:r=[x-r[i]*y for x,y in zip(r,u)]
        j=next((i for i in range(d) if r[i]),None)
        if j is None:continue
        r=[x/r[j] for x in r]
        for i,u in rows.items():
            if u[j]:rows[i]=[x-u[j]*y for x,y in zip(u,r)]
        rows[j]=r
        if len(rows)==d:break
    assert len(rows)==d,(p,k,s,d,len(rows))
    for j in range(d):assert rows[j][:d]==[int(i==j) for i in range(d)]
    def entry(i):return [rows[0][i]+(rows[5][i] if d>5 else 0)]+[rows[j][i] for j in range(6,d)]
    A,B=([entry(t+i) for i in range(n)] for t in [d,d+n])
    print('p, rank, exponent, dimension',p,2*k,s,d)
    return A,B
def check():
    odd()
    A,B=linear(11,8,8)
    assert A[6]==[-6000,-2662,-363]
    A,B=linear(13,6,7)
    assert A[5:8]==[[546,143,13],[416,-260,-39],[156,-169,0]]
    A,B=linear(7,6,10)
    assert B[0]==[Q(-1,7)]
    A,B=linear(7,9,11)
    assert B[2]==[-54,-17]
    A,B=linear(7,9,13)
    assert B[2]==[630,-17] and A[6]==[1470,-49]
    A,B=linear(7,12,12)
    assert B[4]==[0,-1040,-150,-16] and B[5][0]==A[5][0]==84672
    print('all fixed-space theta tests passed')
if __name__=='__main__':check()
