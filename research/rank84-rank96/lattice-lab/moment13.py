from math import factorial,prod
from itertools import product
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
    return prod(prod(range(1,v,2))*r**(v//2) for v,r in zip(c,q))
for r in [1,2]:
    q=[1]*4+[r]
    m=list(comp(5,5))
    print(len(m),rankmod([[ip(a,b,q) for b in m] for a in m],13))
