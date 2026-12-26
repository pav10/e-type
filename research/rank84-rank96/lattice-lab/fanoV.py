from itertools import combinations
from collections import Counter
def m(t):return ((t<<1)^(11 if t>=4 else 0))
def orbits(inv):
    A=[];rem=set(range(1,64))
    while rem:
        x=next(iter(rem))
        w=[]
        for _ in range(7):
            w.append(x);rem.remove(x)
            i,j=x%8,x//8
            j=m(j)
            if inv:j=m(m(m(m(m(j)))))
            x=m(i)+8*j
        A.append(w)
    return A
def Dcheck():
 for inv in [True,False]:
    A=orbits(inv)
    ok=Counter();els=Counter()
    for L in combinations(range(9),3):
        D=set().union(*(set(A[i]) for i in L))
        count=[sum((-1)**((a&x).bit_count()) for x in D) for a in range(1,64)]
        if any(y>5 or (5-y)%4 for y in count):continue
        B=set()
        for i,j,k in combinations(D,3):
            x=frozenset([i,j,k,i^j,j^k,k^i,i^j^k])
            if x<=D and len(x)==7:B.add(x)
        ok[(len(B),sum(i<2 for i in L),tuple(sorted(set(count))))]+=1
        if inv and len(B)==0:els[L]+=1
    print(inv,ok,'no E',list(els)[:2])
if __name__=='__main__':Dcheck()
