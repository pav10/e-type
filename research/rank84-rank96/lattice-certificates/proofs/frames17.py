"""Necessary conditions for the natural Frobenius group of order 17*16."""
from itertools import permutations,product
from collections import Counter
def dot(u,v):return sum(x*y for x,y in zip(u,v))
def frames():
    row=(2,3,1,1,1,1)
    def options(i):
        for c in range(6):
            if c==i or c==1:continue
            for s in product((1,-1),repeat=5):
                z=iter(s)
                v=tuple(2 if j==i else next(z)*(3 if j==c else 1) for j in range(6))
                if dot(v,row)==0:yield v
    opts=[list(options(i)) for i in range(1,6)]
    def visit(A):
        if len(A)==6:
            yield A;return
        for z in opts[len(A)-1]:
            if all(dot(z,x)==0 for x in A):yield from visit(A+(z,))
    return list(visit((row,)))
def norm(A,i):
    return 1 if A[i]>=0 else -1
def orbit(A):
    for p in permutations(range(6)):
        b=A[p[0]]
        if abs(b[p[1]])!=3:continue
        yield tuple(tuple(A[i][j]*norm(b,i)*norm(b,j) for j in p) for i in p)
def reps():
    R=set(frames())
    original=len(R)
    L=[]
    while R:
        A=min(R);q=set(orbit(A))
        assert q<=R
        L.append((A,len(q)))
        R-=q
    assert original==sum(k for _,k in L)
    return L
if __name__=='__main__':
    A=reps()
    print(len(A),sum(k for _,k in A))
    for a,k in A[:8]:
        print(k,a)
