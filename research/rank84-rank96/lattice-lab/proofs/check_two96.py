"""Involutions in a putative rank-96 even unimodular lattice of minimum 10."""
from check_theta96 import Q,mul,isqrt
from check_primes84 import reduce_add
from functools import lru_cache
def powers(a,b):
    x=[[1]+[0]*(len(a)-1)]
    for i in range(b):x.append(mul(x[-1],a))
    return x
@lru_cache(None)
def precomp(T):
    X=powers([(1 if not i else 2)*int(isqrt(i)**2==i) for i in range(T)],48)
    Y=powers([int(isqrt(4*i+1)**2==4*i+1) for i in range(T)],48)
    Z=powers([(-1)**i*v for i,v in enumerate(X[1])],48)
    return X,Y,Z
@lru_cache(None)
def forms(r,T):
    X,Y,Z=precomp(T)
    C=[];D=[];E=[]
    for j in range(r//4+1):
        m=r-4*j
        C.append(([0]*j+mul(X[m],Y[4*j]))[:T])
        D.append([Q(x,16**j) for x in mul(X[m],Z[4*j])])
        E.append([x*Q(2)**(m-4*j) for x in ([0]*(m//4)+mul(Y[m],X[4*j]))[:T]])
    return C,D,E
def calculate(r,s,kind,T=15):
    if not kind and r%4:return
    rows={}
    C,D,E=forms(r,T)
    for a,b,c in zip(C,D,E):
        b=[x*Q(2)**((s-r)//2) for x in b]
        extra=([x-y for x,y in zip(a,c)]+b[1::2] if not kind else [x for i,x in enumerate(c) if 4*i+r%4<5])
        if s==r:extra+=[x-y for x,y in zip(a,b)]
        q=a[:5]+b[:5]+extra
        reduce_add(rows,q+c+a+b)
    h=len(q)
    target=lambda i:int(i in (0,5))
    v=[i for i in rows if i<h and target(i)]
    if any(sum(rows[i][j] for i in v)!=target(j) for j in range(h)):return
    free=[i for i in rows if i>=h]
    assert len(free)<=1,(r,s,kind,free)
    if free:assert kind and 5<=4*(free[0]-h)+r%4<10,(r,s,kind,h,free)
    for w in ([0,2] if free else [0]):
        z=[sum(rows[i][j] for i in v)+sum(rows[i][j]*w for i in free) for j in range(h,h+3*T)]
        c,a,b=z[:T],z[T:2*T],z[2*T:]
        if any(x<0 or int(x)!=x for x in z) or any(x%2 for u in (a,b,c) for x in u[1:]):continue
        if any(x<y for x,y in zip(a,b)):continue
        if kind and any(b[4*i+r%4]<x for i,x in enumerate(c) if 4*i+r%4<T):continue
        yield tuple(map(int,(r,s,kind,w,a[5],b[5],a[6],b[6],c[3])))
def main():
    assert __debug__
    ok=[t for r in range(1,49) for s in range(r%2,r+1,2) for kind in range(2) for t in calculate(r,s,kind)]
    for t in ok:print(t)
    assert [(r,s,t,w) for r,s,t,w,*_ in ok]==[(48,s,t,w) for s in range(42,49,2) for t in ([0,1] if s==48 else [1]) for w in ([0,2] if t else [0])]
    for r,s,t,w,a,b,d,e,c in ok:
        if t:assert all(any(x%p for x in [a,b,d,e,c,w]) for p in [5,7,13,17])
        else:assert d==e==52416000 and d%17
if __name__=='__main__':main()
