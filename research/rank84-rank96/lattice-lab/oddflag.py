"""Moving spaces of C_p:C_(p-1) of odd multiplicity in rank 96."""
from base import *
from etype.core import _kron
from itertools import combinations_with_replacement,product,combinations
from collections import Counter
from functools import lru_cache
import numpy as np
def frame(p0):
    n=7 if p0==13 else 5;f=96-(p0-1)*n
    return n,f
def normtypes(P):
    n,f=frame(P);h=(P-1)//2
    for b in range((n//2)+1):
        for idx in combinations_with_replacement(range(1,h),b):
            vals=list(idx)+[h]*(n-2*b)+[2*h-j for j in idx]
            freq=Counter(vals)
            if P==19 and any(j%3 for j in idx):continue
            yield idx,freq
def expressions(P,n,freq):
    # Possible rational characters on the fixed lattice, by order of eigenvalue.
    e=P-1
    ds=[d for d in range(1,e+1) if e%d==0]
    dims={d:int(p.eulerphi(d)) for d in ds}
    mins={d:max([freq[i] for i in range(1,e) if e//math.gcd(i,e)==d]+[0]) for d in ds}
    def rec(acc,s,j):
        if j==len(ds):
            if s==n:yield dict(zip(ds,acc))
            return
        d=ds[j]
        for a in range(mins[d],(n-s)//dims[d]+1):
            yield from rec(acc+[a],s+a*dims[d],j+1)
    yield from rec([],0,0)
def vb(dim):
    if dim==0:return 0.
    vals={1:1,2:2/math.sqrt(3),3:2**(1/3),4:math.sqrt(2),5:2**(3/5),6:2/3**(1/6),7:2**(6/7),8:2}
    return vals.get(dim,2/math.pi*math.gamma(2+dim/2)**(2/dim))
def filt(P,f,idx,freq,expr):
    e=P-1
    D=list(expr)
    # Rational summands with p parts a_d. Their own discriminant at all
    # other primes divides the index forced by cyclotomic resultants.
    for mask in range(1,2**len(D)-1):
        S={d for i,d in enumerate(D) if mask>>i&1}
        r=sum(int(p.eulerphi(d))*expr[d] for d in S)
        if r==0 or r==f:continue
        k=sum(v for j,v in freq.items() if e//math.gcd(j,e) in S)
        scale=1
        for a,b in product(S,set(D)-S):
            if not min(expr[a],expr[b]):continue
            c=abs(int(p.polresultant(p.polcyclo(a),p.polcyclo(b))))
            scale*=c**min(expr[a],expr[b])
        if vb(r)*(P**k*scale)**(1/r)<10-1e-8:return False
    return True
def survivors(P):
    n,f=frame(P)
    for ix,freq in normtypes(P):
        choices=[u for u in expressions(P,f,freq) if filt(P,f,ix,freq,u)]
        if choices:yield ix,freq,choices
def lines(d,P):
    for j in range(d):
        for w in product(range(P),repeat=d-j-1):yield [0]*j+[1]+list(w)
def signedline(u,P):
    def fm(x):
        y=sorted(min(t,P-t) for t in [(a*x)%P for a in u])
        return tuple(y)
    return min(fm(x) for x in range(1,(P+1)//2))
def starters(P):
    n,_=frame(P)
    Q=set()
    for a in combinations_with_replacement(range(P//2+1),n):
        if any(a) and sum(x*x for x in a)%P==0:Q.add(signedline(a,P))
    return sorted(Q)
def extend(U,P):
    n=len(U[0]);k=len(U)
    V=p.Mod(mat(U),P)
    W=p.matker(V)
    D=p.matconcat([tr(V),W])
    piv=p.matindexrank(D)[1]
    assert list(piv[:k])==list(range(1,k+1))
    X=p.lift(p.Mat([D[int(i)-1] for i in piv[k:]]))
    assert X.ncols()==n-2*k
    B=np.array(ml(X),np.int64)
    a=np.array(list(lines(B.shape[1],P)),np.int64)
    y=a@B.T%P
    for w in y[(y*y).sum(axis=1)%P==0]:yield U+[w.tolist()]
def pruned(P,r):
    if not r:
        yield [];return
    S=starters(P)
    for w in S:
        if r==1:yield [list(w)];continue
        for V in extend([list(w)],P):
            # Keep the globally least line of the plane as the anchor.
            f,g=V
            if any(signedline([x+t*y for x,y in zip(g,f)],P)<w for t in range(P)):continue
            if r==2:yield V;continue
            for U in extend(V,P):
                yield U
def raw_lattice(P,spaces,b,neg=False):
    n,f=frame(P)
    e0=P-1;g=int(p.znprimroot(P));ell=e0//b
    ts=[(i+1)*b-(b//2 if neg else 0) for i in range(ell)]
    blocks=[]
    for t in ts:
        if t not in spaces:continue
        C=spaces[t]
        if len(C)==0:continue
        blocks.append(_kron(p.Mat(col([pow(g,-j*t,P) for j in range(ell)])),C))
    B=p.matconcat(blocks+[P*e(n*ell)])
    X=p.mathnf(p.lift(p.Mod(B,P)) if False else B,4)[0]
    R=e(ell) if neg else e(ell)+b*p.matrix(ell,ell,[1]*(ell*ell))
    Q=gram(X,_kron(R,e(n)))/P
    assert Z(Q)
    return X,Q
def ort(C,n,P):
    if len(C)==0:return e(n)
    return p.lift(p.matker(p.Mod(tr(C),P)))
def full(P,c):
    n,f=frame(P);m=(P-1)//2
    a={**c,P-1:e(n)}
    for ix,C in c.items():a[P-ix]=ort(C,n,P)
    return a
def witness(P,c,b,neg=False,block=25):
    X,H=raw_lattice(P,full(P,c),b,neg)
    limit=9//b
    L=p.qflllgram(H,1);G=gram(L,H)
    k=min(range(len(G)),key=lambda i:G[i,i])
    if G[k,k]<=limit:w=e(len(G))[k]
    elif len(G)<=48:
        v=p.qfminim(G,limit,1,2)
        if not v[0]:return None
        w=v[2][0]
    else:
        z,x=bkz_shortest(G,block=block,target=limit,input_coords=True)
        if z>limit:return None
        w=col(x)
    z=X*L*w
    assert 0<q(w,G)<=limit
    return list(map(int,z))
if __name__=='__main__':
    for P in [13,19]:
        print('signed lines',P,len(starters(P)))
        for i,freq,choices in survivors(P):print(P,i,len(choices),choices[:2])
