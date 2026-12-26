from proofs.check_theta96 import *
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
if __name__=='__main__':
    import sys
    for p in map(int,sys.argv[1:]):
        ok=[]
        for r,s in types(p):
            if not r:continue
            u=test(p,r,s);v=test(p,r,s,True)
            if u is not False and v is not False:
                ok.append((r,s,u,v))
            print(p,r,s,u,v,flush=True)
        print('survive',p,ok,flush=True)
