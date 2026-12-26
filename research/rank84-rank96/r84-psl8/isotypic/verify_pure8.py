"""Exact Coxeter-Todd obstruction for the fourfold degree-21 character of PSL2(8).
Requires only the Python standard library. See root-graph.md.
"""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import isqrt
from pathlib import Path
import json

if not __debug__:
    raise RuntimeError("Assertions required")


def dot(v,w):
    return sum(a*b for a,b in zip(v,w))


def transpose(A):
    return tuple(zip(*A))


def mat(A,B):
    cols=transpose(B)
    return tuple(tuple(dot(v,w) for w in cols) for v in A)


def eye(n,k=1):
    return tuple(tuple(k*int(i==j) for i in range(n)) for j in range(n))


def positive3(M):
    (a,b,c),(_,d,e),(_,_,f)=M
    return a>0 and a*d>b*b and a*d*f+2*b*c*e>a*e*e+d*c*c+f*b*b


# Matrix on each forced ordered triple of orthogonal roots.
T=((-1,-1,1),(-1,0,0),(1,0,1))


def patterns():
    # Multiplication by xi in the basis 1, xi, xi^2-2.
    A=((0,2,-1),(1,0,1),(0,1,0))
    stats=Counter()
    forced=[]
    for a,b in product(range(-6,7,2),repeat=2):
        c=-a-b
        if abs(c)>6:
            continue
        H=((4,a,b),(a,8+b,a-4),(b,a-4,8+c))
        if not positive3(H):
            continue
        short=[]
        for v in product(range(-2,3),repeat=3):
            if not any(v):
                continue
            n=dot(v,[dot(r,v) for r in H])
            if n<4:
                break
            if n==4:
                short.append(v)
        else:
            # Coefficients modulo two are an F2 basis of F8, so XOR is addition.
            classes={sum((j%2)<<k for k,j in enumerate(v)) for v in short}
            assert 0 not in classes
            if any(x^y in classes for x,y in combinations(classes,2)):
                stats["forbidden binary line"]+=1
                continue
            s=a*a+b*b+c*c
            stats[s]+=1
            if s<=8:
                continue
            assert s==32
            for triple in permutations(short,3):
                X=transpose(triple)
                if mat(triple,mat(H,X))==eye(3,4) and mat(A,X)==mat(X,T):
                    forced.append((a,b,c))
                    break
            else:
                raise AssertionError("missing normalized root triple")
    assert stats=={0:1,8:6,32:3,"forbidden binary line":3}
    print("Patterns",dict(stats),"forced triples",forced)


def short_vectors(gram):
    """Enumerate the complete shell through four by exact rational LDL."""
    n=len(gram)
    A=[list(map(Q,r)) for r in gram]
    for i in range(n):
        d=A[i][i]
        assert d>0
        for j in range(i+1,n):
            A[i][j]/=d
        for j in range(i+1,n):
            for k in range(j,n):
                A[j][k]-=A[i][j]*d*A[i][k]
    x=[0]*n
    def visit(i,rem):
        if i<0:
            if any(x):
                assert rem==0
                yield tuple(x)
            return
        r=rem/A[i][i]
        c=sum((A[i][j]*x[j] for j in range(i+1,n)),Q(0))
        a,b=c.numerator,c.denominator
        s=isqrt((r.numerator*b*b)//r.denominator)
        for k in range(-((s+a)//b),1+(s-a)//b):
            x[i]=k
            yield from visit(i-1,rem-A[i][i]*(c+k)**2)
    yield from visit(n-1,Q(4))


def roots():
    data=json.loads(Path(__file__).with_name("ct-pure.json").read_text())
    H=tuple(map(tuple,data["gram"]))
    D=data["dual"]
    assert H==transpose(H) and mat(H,D)==eye(12,3)
    V=list(map(tuple,data["root_pairs"]))
    assert len(V)==378
    vectors=V+[tuple(-x for x in v) for v in V]
    lookup={v:i for i,v in enumerate(vectors)}
    assert len(lookup)==756
    assert set(lookup)==set(short_vectors(H))
    # The fourth moment of 378 pairs. D = 3 H^(-1).
    columns=transpose(V)
    pairs=[(i,j)for i in range(12) for j in range(i,12)]
    tensor={(i,j):tuple(a*b for a,b in zip(columns[i],columns[j])) for i,j in pairs}
    for (i,j),(k,l) in product(pairs,repeat=2):
        assert dot(tensor[i,j],tensor[k,l])==4*(D[i][j]*D[k][l]+D[i][k]*D[j][l]+D[i][l]*D[j][k])
    assert 3*36*2*24==5184
    assert 8*(378-89)+32*89<5184
    print("756 roots, fourth moment 5184, at least 90 exceptional pairs")
    generators=[]
    for g in data["generators"]:
        assert mat(transpose(g),mat(H,g))==H
        generators.append(tuple(lookup[w] for w in mat(vectors,transpose(g))))
    pairings=mat(mat(vectors,H),transpose(vectors))
    assert all(pairings[i][i]==4 for i in range(756))
    return pairings,generators


def compose(g,h):
    return tuple(g[i] for i in h)


def inverse(g):
    a=[None]*len(g)
    for i,j in enumerate(g):
        a[j]=i
    return tuple(a)


def first_triples(seq,pool,gens):
    """Orbit representatives, using a subgroup of each prefix stabilizer."""
    seen=set()
    for root in pool:
        if root in seen:
            continue
        orbit=[root]
        send={root:tuple(range(756))}
        for i in orbit:
            for g in gens:
                if g[i] not in send:
                    send[g[i]]=compose(g,send[i])
                    orbit.append(g[i])
        seen.update(orbit)
        if len(seq)==2:
            yield seq+(root,)
            continue
        cands=[x for x in pool if R[root][x]==0]
        # Any collection of Schreier generators gives safe further identifications.
        stabilize={}
        back={x:inverse(g) for x,g in send.items()}
        for i,g in product(orbit,gens):
            perm=compose(back[g[i]],compose(g,send[i]))
            assert all(perm[x]==x for x in seq+(root,))
            stabilize[tuple(perm[x] for x in cands)]=perm
            if len(stabilize)==51:
                break
        yield from first_triples(seq+(root,),cands,list(stabilize.values()))


def cross_matrices():
    # Since the roots from distinct triples are different even up to sign,
    # every entry of their cross matrix is in [-2,2].
    out=set()
    for a,b,c,d,e,f in product(range(-2,3),repeat=6):
        M=((a,b,c),(b,d,e),(c,e,f))
        if mat(M,T)!=mat(T,M):
            continue
        if all(positive3(tuple(tuple(4*(i==j)+s*M[i][j] for j in range(3))
                               for i in range(3))) for s in (-1,1)):
            out.add(M)
    print("Cross pairings",len(out))
    return out


def neighbors(first,valid):
    by_pairings=defaultdict(list)
    for i,r in enumerate(R):
        by_pairings[tuple(r[j]for j in first)].append(i)
    out=[]
    for M in valid:
        a,b,c=[by_pairings[row] for row in M]
        for i in a:
            if i>=378:  # quotient by simultaneous negation
                continue
            for j in b:
                if R[i][j]:
                    continue
                for k in c:
                    if not R[i][k] and not R[j][k]:
                        out.append((i,j,k))
    assert len(set(out))==len(out)
    return out


def peel(first,valid):
    vertices=neighbors(first,valid)
    n=len(vertices)
    adj=[set() for _ in vertices]
    for i,(r,s,t) in enumerate(vertices):
        A,B,C=R[r],R[s],R[t]
        for j in range(i):
            x,y,z=vertices[j]
            if ((A[x],A[y],A[z]),(B[x],B[y],B[z]),(C[x],C[y],C[z])) in valid:
                adj[i].add(j)
                adj[j].add(i)
    remaining=set(range(n))
    counts=[n]
    while remaining:
        new={i for i in remaining if len(adj[i]&remaining)>=28}
        assert len(new)<len(remaining)
        remaining=new
        counts.append(len(remaining))
    print("First triple",first,"successive graph sizes",counts)


if __name__=="__main__":
    patterns()
    R,gens=roots()
    valid=cross_matrices()
    reps=list(first_triples((),range(756),gens))
    assert len(reps)==2
    for first in reps:
        peel(first,valid)
    print("Pure case excluded.")
