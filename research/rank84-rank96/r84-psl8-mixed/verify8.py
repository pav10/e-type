"""Necessary character and local conditions at rank 84 for PSL2(8) and PSL2(8).3."""
from collections import Counter
from itertools import product
from pathlib import Path
import json
import sys

if not __debug__:
    raise RuntimeError("Run with assertions enabled")
path = Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name("table8.txt")
S,T,fusions = [json.loads(t[2:]) for t in path.read_text().splitlines() if t.startswith("@@")]
assert S[0]=="L2(8)" and T[0]=="L2(8).3" and fusions
assert S[2]==[[1,1,[1],3],[7,2,[-1],0],[9,4,[1],-1],[9,5,[1],-1],[9,3,[1],-1]]
assert [c[1][0] for c in S[3]]==[1,7,21,8,27]
assert [c[1][0] for c in T[3]]==[1,2,7,14,21,8,16,27]


def dot(m,r):
    return sum(a*b for a,b in zip(m,r))


def tuples(d,n):
    if len(d)==1:
        if n%d[0]==0:
            yield (n//d[0],)
        return
    for j in range(1+n//d[-1]):
        for m in tuples(d[:-1],n-d[-1]*j):
            yield m+(j,)


def trace(m,rows):
    return [dot(m,x) for x in zip(*(r[1] for r in rows))]


def candidates(table):
    name,orders,_,rows = table
    raw = faithful = 0
    out=[]
    for m in tuples([r[1][0] for r in rows],84):
        raw+=1
        x = trace(m,rows)
        if x.count(84)!=1:
            continue
        faithful+=1
        if any(q==2 and v!=-84 and (abs(v)>12 or abs(v)==10)
               or q==3 and v!=-42 and not -9<=v<=30
               or q==7 and v not in [-14,0] for q,v in zip(orders,x)):
            continue
        assert all(v==0 for q,v in zip(orders,x) if q==7)
        out.append(m)
    print(name, "degree 84 sums",raw,"faithful",faithful,"prime tests",len(out))
    return out


def local(m):
    t,r,s,d,k=m
    vals=trace(m,S[3])
    assert t+d==k and vals[1]==8*k-12
    brauer=tuple(dot(m,x) for x in zip(*(r[2] for r in S[3])))
    assert brauer==(k,12-4*k,k,k,k)
    splits=[]
    for a,b,c in product(*(range(v+1) for v in brauer[:3])):
        if a+7*b+27*c!=42:
            continue
        # Order-seven fixed dimension on a 42-dimensional factor, and
        # the trace of the inverting involution on that fixed subspace.
        rank=a+b+3*c
        tr=a-b+3*c
        assert rank==6
        splits.append(((rank+tr)//2,(rank-tr)//2))
    if not splits:
        return "no ternary split"
    if k in (1,2):
        # The rank-four eigenspace has 3-exponent two on both dual sides.
        # gamma_4^4 = 4. Its discriminant exponents at 2 and 3 are s and a.
        possibilities=[(s,a) for s in (0,2,4) for a in range(5)
                       if 4**4<=4*2**s*3**min(a,4-a)]
        assert possibilities==[(4,2)]
        side=0 if k==1 else 1
        if all(u[side]!=2 for u in splits):
            return "rank four at 3"
        if d==1:
            return "rank four at 2"
    return "open"


def restrict(m):
    a,b,c,d,e,f,g,h=m
    n=(a+2*b,c+2*d,e,f+2*g,h)
    y=trace(m,T[3])
    for fusion in fusions:
        assert [y[j-1] for j in fusion]==trace(n,S[3])
    return n


def report(table):
    rows=candidates(table)
    counts=Counter()
    opened=[]
    for m in rows:
        n=m if table is S else restrict(m)
        reason=local(n)
        if table is T and n[-1]==0:
            reason="cyclic blocks"
        counts[reason]+=1
        if reason=="open":
            opened.append(m)
    print("Outcomes",dict(counts))
    for m in sorted(opened):
        print(m,"restricts to",m if table is S else restrict(m))
    print("Mixed among these",sum(sum(i>0 for i in m)>1 for m in opened))
    return set(opened)


base=report(S)
ext=report(T)
assert len(base)==6 and len(ext)==12
assert set(map(restrict,ext))=={m for m in base if m[-1]==2}
