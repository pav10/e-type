"""Prime-order restrictions in dimension 96. Requires only the Python standard library."""
from check_theta96 import *
from math import factorial
def basis(N,k,s,n):
    if N==5 or N==3:
        assert s%2==(k if N==3 else k//2)%2
        if N==5:a,b,w=5,-1,2
        else:a,b,w=9,-3,3
        F=eta(a,b,N,n);G=eta(b,a,N,n)
        r=k//w
        assert dim(N,k,s)==r+1
        A=[1]+[0]*(n-1)
        if N==3:
            A=[0]*n
            for i in range(-n,n+1):
                for j in range(-n,n+1):
                    v=i*i+i*j+j*j
                    if v<n:A[v]+=1
        forms=[prod([(A,k-r*w),(F,r-i),(G,i)],n) for i in range(r+1)]
        for i,f in enumerate(forms):
            h=s-k+(a-w)*(r-2*i)
            assert h%2==0 and f[i]==1 and not any(f[:i])
            yield f,[Q(N)**(h//2)*x for x in forms[-1-i]]
    elif N==7 and k%3==0:
        assert s%2==k%2
        F=eta(7,-1,N,n);G=eta(-1,7,N,n);H=eta(3,3,N,n)
        r=k//3
        assert dim(N,k,s)==2*r+1
        forms=[prod([(F,r-(i+1)//2),(G,i//2),(H,i%2)],n) for i in range(2*r+1)]
        for i,f in enumerate(forms):
            h=s-k+4*(r-i)
            assert h%2==0 and f[i]==1 and not any(f[:i])
            yield f,[Q(N)**(h//2)*x for x in forms[-1-i]]
    else:
        yield from series(N,k,s,n)
def equations(N,k,s,f,g,t=24):
    d=dim(N,k,s)
    n=max(t,d+1,f+3,g+3)
    order=[(0,i) for i in range(f)]+[(1,i) for i in range(g)]
    order+=[(1,i) for i in range(g,n)]+[(0,i) for i in range(f,n)]
    rows={}
    for F,G in basis(N,k,s,n):
        y=F,G
        r=[Q(y[i][j]) for i,j in order]
        for i,u in sorted(rows.items()):
            if r[i]:r=[v-r[i]*w for v,w in zip(r,u)]
        j=next((i for i,v in enumerate(r) if v),None)
        if j is None:continue
        r=[v/r[j] for v in r]
        for i,u in rows.items():
            if u[j]:rows[i]=[x-u[j]*y for x,y in zip(u,r)]
        rows[j]=r
        if len(rows)==d:break
    assert len(rows)==d,(N,k,s,d,len(rows))
    free=[i for i in sorted(rows) if i>=f+g]
    A,B=[None]*n,[None]*n
    for j,(h,i) in enumerate(order):
        y=sum(u[j] for v,u in rows.items() if v in (0,f))
        z=[y]+[rows[a][j] for a in free]
        if j<f+g and z!=[int(i==0)]+[0]*len(free):return None,(h,i,z)
        (A,B)[h][i]=z
    return A,B
def herm(d):
    small={2:Q(4,3),4:4,6:Q(64,3),8:256}
    if d in small:return small[d]
    return Q(200000,314159)**d*factorial(d//2+1)**2
def types(p):
    for m in range(1,96//(p-1)+1):
        r=96-m*(p-1)
        n=min(r,96-r)
        for s in range(m%2,min(r,m)+1,2):
            if not n or 10**n<=herm(n)*p**s:yield (r,s)
def test(p,r,s,move=False,info=False):
    n=96-r if move else r
    if not n or s==n and n%8:return False
    if not s:return 'trivial'
    g=5*(p-1)//2 if move else 1
    a,b=equations(p,n//2,s,5,g,t=21)
    if not a:
        if info:print('  eq',b[0],b[1],b[-1][0])
        return False
    x=[(j,i,v) for j,t in enumerate([a,b]) for i,v in enumerate(t) if any(v) and max(v)<=0]
    if info:
        for j,i,v in x[:1]:print('  inequality',j,i,' '.join(map(str,v)))
    if any(v[0]<0 for j,i,v in x):return False
    return len(a[0])-1 if not x else -len(a[0])
from math import prod as multiply

def comp(n,d):
    if n==1:yield (d,);return
    for j in range(d+1):
        for x in comp(n-1,d-j):yield (j,)+x
def rankmod(a,p):
    rows={}
    for x in a:
        x=[v%p for v in x]
        for k,u in sorted(rows.items()):
            if x[k]:x=[(t-x[k]*s)%p for t,s in zip(x,u)]
        j=next((k for k,v in enumerate(x) if v),None)
        if j is not None:rows[j]=[t*pow(x[j],-1,p)%p for t in x]
    return len(rows)
def ip(a,b,q):
    c=[i+j for i,j in zip(a,b)]
    if any(v%2 for v in c):return 0
    return multiply(multiply(range(1,v,2))*r**(v//2) for v,r in zip(c,q))
def shell14():
    n=8
    E=[1]+[240*sum(d**3 for d in range(1,i+1) if i%d==0) for i in range(1,n)]
    delta=eta(24,0,1,n)
    x=prod([(E,12)],n)
    for j in range(1,5):
        A=prod([(E,12-3*j),(delta,j)],n)
        x=[u-x[j]*v for u,v in zip(x,A)]
    assert x[1:5]==[0]*4 and x[7]==4164608980546560000
    scale=Q(x[7]*14**5,multiply(range(96,106,2)))
    assert scale.denominator==1 and scale.numerator%13!=0
    return int(scale)
def moment():
    a,b=linear(13,6,7)
    assert a[7]==[156,-169,0]
    t=shell14()
    for r in [1,2]:
        q=[1]*4+[r];m=list(comp(5,5))
        h=rankmod([[t*ip(a,b,q) for b in m] for a in m],13)
        assert h==91>156//2
        print('rank modulo 13 for diagonal',q,h,'> 78')
def main():
    assert __debug__
    for p in range(11,98):
        if any(p%j==0 for j in range(2,isqrt(p)+1)):continue
        assert list(types(p))=={11:[(16,8),(6,5)],13:[(12,7),(0,0)],17:[(0,0)],19:[(6,5)]}.get(p,[]),(p,list(types(p)))
    print('prime types above 7 before fixed-lattice tests confirmed')
    moment()
    A,B=linear(7,12,12)
    assert B[4]==[0,-1040,-150,-16]
    assert sum(A[i][0] for i in [5,7,9])==25280640>2**24+2**12
    # With nonzero fixed rank 18 and fixed-point-free as the only options,
    # an elementary abelian group of order 49 is impossible.
    assert all(96+7*r!=18*b for b in range(9) for r in range(19) if r%6==0)
    assert all(m%7 for m in [13,16])
    for p in (3,5,7):
        ok=[(r,s) for r,s in types(p) if r and test(p,r,s) is not False and test(p,r,s,True) is not False]
        print('prime',p,'remaining nonzero fixed-space types',ok)
        assert ok=={3:[(48,24),(42,27),(36,28),(36,30),(32,32),(30,29),(24,24)],
                    5:[(32,16),(28,17),(24,16),(24,18),(20,17),(20,19),(16,16),(8,8)],
                    7:[(24,12),(18,13)]}[p]
if __name__=='__main__':main()
