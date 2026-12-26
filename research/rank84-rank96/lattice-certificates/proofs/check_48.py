"""The graph gluing calculation, with independent binary linear algebra. Python 3.10+."""
import json
from pathlib import Path
from collections import Counter
if not __debug__:raise RuntimeError('Run without -O')
j=json.loads(Path(__file__).with_name('glue48.json').read_text())
G=j['G']
n=len(G)
assert n==48 and list(map(list,zip(*G)))==G and all(G[i][i]%2==0 for i in range(n))
def dot(x,y):return sum(a*b for a,b in zip(x,y))
def mv(A,x):return [dot(a,x) for a in A]
def norm(x):return dot(x,mv(G,x))
def positive_unimodular():
    T=G
    d=1
    for k in range(n):
        pivot=T[k][k]
        assert pivot>0
        for i in range(k+1,n):
            for l in range(k+1,n):
                num=T[i][l]*pivot-T[i][k]*T[k][l]
                assert num%d==0
                T[i][l]=num//d
        d=pivot
    assert d==1
def packed(x):return sum((t&1)<<i for i,t in enumerate(x))
def columns(M):return tuple(map(packed,zip(*M)))
def orthogonal(A):
    assert len(A)==n and all(len(a)==n for a in A)
    At=list(zip(*A))
    assert [mv(At,mv(G,x)) for x in At]==G
    return columns(A)
def bits(c):
    while c:
        x=c&-c
        yield x.bit_length()-1
        c-=x
def image(A,x):
    out=0
    for i in bits(x):out^=A[i]
    return out
def mul(A,B):return tuple(image(A,c) for c in B)
def add(A,B):return tuple(a^b for a,b in zip(A,B))
def trans(A):return tuple(sum(((a>>i)&1)<<k for k,a in enumerate(A)) for i in range(n))
Id=tuple(1<<i for i in range(n))
H=list(map(orthogonal,j['gensH']))
T=list(map(orthogonal,j['gensT']))
S=orthogonal(j['sigma'])
assert all(mul(h,t)==mul(t,h) for h in H for t in T)
W=columns(G)
def prod(M,N):
    # Flatten M^t G N into one integer, in column order
    x=mul(trans(M),mul(W,N))
    return sum(a<<(n*i) for i,a in enumerate(x))
def commutant(H):
    # Unknown columns are stored as consecutive strings of n bits.
    piv={}
    for h in H:
        ht=trans(h)
        for i in range(n):
            for l in range(n):
                x=(ht[l]<<(n*i)) ^ sum(1<<(k*n+l) for k in bits(h[i]))
                while x:
                    p=x.bit_length()-1
                    if p not in piv:piv[p]=x;break
                    x^=piv[p]
    for k in sorted(set(range(n*n))-piv.keys()):
        b=1<<k
        for r in sorted(piv):
            if (b&piv[r]).bit_count()&1:b^=1<<r
        y=tuple((b>>(i*n))&((1<<n)-1) for i in range(n))
        assert all(mul(h,y)==mul(y,h) for h in H)
        yield y
def count_orthogonal(B):
    a=[[prod(x,y) for y in B] for x in B]
    gram=prod(Id,Id)
    count=0
    for t in range(1<<len(B)):
        z=0
        for i in bits(t):
            z^=a[i][i]
            for r in bits(t&((1<<i)-1)):z^=a[i][r]^a[r][i]
        count+=int(z==gram)
    return count
def qform(f):
    assert prod(f,f)==prod(Id,Id)
    for k,c in enumerate(f):
        inds=list(bits(c))
        assert (sum(G[a][b] for a in inds for b in inds)-G[k][k])%4==0
def check(rows,gens,left,right,extra=()):
    keys=set()
    hist=Counter()
    for m,x,y in rows:
        assert len(x)==len(y)==n
        f=columns(m)
        assert f not in keys and all(mul(h,f)==mul(f,h) for h in gens)
        qform(f)
        assert image(f,packed(x))==packed(y)
        a,b=norm(x),norm(y)
        assert 0<a+b<=16
        hist[tuple(sorted((a,b)))]+=1
        seen={f};queue=[f]
        for z in queue:
            for w in [mul(g,z) for g in left]+[mul(z,g) for g in right]+[mul(a,mul(z,b)) for a,b in extra]:
                if w not in seen:
                    assert w not in keys
                    seen.add(w)
                    queue.append(w)
        keys|=seen
    return keys,hist
def closure(gs):
    seen={Id};queue=[Id]
    for x in queue:
        for g in gs:
            y=mul(g,x)
            if y not in seen:
                seen.add(y)
                queue.append(y)
    return seen
def main():
    B=list(commutant(H))
    assert len(B)==16
    size=count_orthogonal(B)
    K,t=check(j['H'],H,T,T)
    assert size==len(K)==720
    print('Diagonal H. Endomorphism dimension',len(B),'isometries',len(K),'representatives',sum(t.values()),t)
    # Find an integral normalizer of S via its reduction. Each element of the
    # generated group lifts to an integral isometry of G.
    D=closure(H)
    powers=[Id]
    for _ in range(13):powers.append(mul(S,powers[-1]))
    assert powers[-1]==Id and S!=Id
    a=next(x for x in D if mul(x,S)==mul(powers[2],x))
    b=next(x for x in D if mul(x,a)==Id)
    V=[tuple(0 for _ in range(n))]
    for c in powers[:12]:V+=[add(c,z) for z in V]
    assert len(set(V))==4096 and powers[12] in V
    K,t=check(j['scalar'],[S],[S],[S],[(a,b)])
    assert len(K)==65 and K=={v for v in V if prod(v,v)==prod(Id,Id)}
    print('Scalar maps. Isometries',len(K),'representatives',sum(t.values()),t)
    positive_unimodular()
if __name__=='__main__':main()
