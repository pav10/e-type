"""Verify the 43:21 certificate by integer arithmetic in the power basis."""
from pathlib import Path
from collections import Counter
from itertools import product
from math import comb
import json
if not __debug__:raise RuntimeError('Run without -O')
def mul(z,w):
    a,b=z;c,d=w
    return (a*c-11*b*d,a*d+b*c+b*d)
def cj(z):a,b=z;return (a+b,-b)
def norm(z):return mul(z,cj(z))[0]
def norm2(par,w):
    # With the conjugates of the two input coordinates relative to the column convention.
    a,b,t,c=par;x=w[:2];y=w[2:]
    d,e=mul(mul(x,(b,t)),cj(y))
    return a*norm(x)+c*norm(y)+2*d+e
def J(v):
    x,y,a,b=v
    return (-11*y,x+y,-11*b,a+b)
def mv(R,v):return tuple(sum(i*j for i,j in zip(w,v)) for w in R)
def sub(a,b):return tuple(x-y for x,y in zip(a,b))
def det(A):
    if len(A)==1:return A[0][0]
    return sum((-1)**j*c*det([row[:j]+row[j+1:] for row in A[1:]]) for j,c in enumerate(A[0]))
def read(name):return json.loads(Path(__file__).with_name(name+'.json').read_text())
def binary():
    z=read('binary43');types=z['types'];seen=set()
    for a in range(1,9):
        for i,j in product(range(a),repeat=2):
            b,t=(min([u,u-a],key=abs) for u in (i,j))
            c,r=divmod(3+norm((b,t)),a)
            if r==0:seen.add((a,b,t,c))
    assert len(seen)==len(z['checks'])==40
    assert all(tuple(x) in seen for x in types)
    for h in z['checks']:
        par=tuple(h['par']);seen.remove(par)
        if 'vector' in h:
            assert 0<norm2(par,h['vector'])<par[0]
            continue
        R=h['change'];q=types[h['index']]
        assert abs(det(R))==1
        tri=set()
        for v in product((0,1),repeat=4):
            u=mv(R,v)
            assert norm2(par,u)==norm2(q,v)
            if any(v):
                assert mv(R,J(v)) in (J(u),sub(u,J(u)))
                tri.add(mv(R,J(v))==J(u))
        assert len(tri)==1
    assert not seen
    return types
def divpi(u,k):
    if k>=42:
        if any(x%43 for x in u):return False
        return divpi([x//43 for x in u],k-42)
    return all(sum(comb(i,j)*x for i,x in enumerate(u))%43==0 for j in range(k))
def tr(x,y,k=0):
    # Tr(conj(x) zeta^k y) = 43 dot(x,shift(y)) - sum(x) sum(y).
    return 43*sum(a*y[(i-k)%43] for i,a in enumerate(x))-sum(x)*sum(y)
def main():
    types=binary()
    case=set()
    for j,(a,b,t,c) in enumerate(types):
        assert c%43
        for x in range(43):
            if (a+(2*b+t)*x+c*x*x)%43==0:
                for i in range(11):case.add((j,i,x))
    assert len(case)==110
    qr={i*i%43 for i in range(1,43)}
    stats=Counter()
    for j,i,x,v,w in read('vectors43'):
        case.remove((j,i,x%43))
        a,b,t,c=types[j]
        assert len(w)==84 and all(type(i)==int for i in w)
        u,y=w[:42],w[42:]
        assert divpi(u,42-i) and divpi([s-x*r for r,s in zip(u,y)],43+i)
        u.append(0);y.append(0)
        q=a*tr(u,u)+c*tr(y,y)+2*((b+t)*tr(u,y)+t*sum(tr(u,y,k) for k in qr))
        assert q==v*43**3 and v in range(2,16,2)
        stats[v]+=1
    assert not case
    print('43:21 verified. Binary forms 40, representatives',len(types),'witness norms',sorted(stats.items()))
if __name__=='__main__':main()
