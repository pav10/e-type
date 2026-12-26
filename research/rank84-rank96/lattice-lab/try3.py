from base import *
A=list(map(mat,read(IN/'u3sat.json')['gen']))
a=list(map(mat,read(PR/'unitary6.json')['U']))
from itertools import product
seen=set()
for r in range(1,7):
    for w in product(range(len(A)),repeat=r):
        g=math.prod((A[i] for i in w),start=e(42))
        k=next((k for k in (1,2,4) if g**(3*k)==e(42) and g**k!=e(42)),None)
        if k is None:continue
        g=g**k
        h=math.prod((p.Mod(a[i],2) for i in w),start=e(6))**k
        ch=(int(p.trace(g)),int(p.matrank(h-e(6))))
        if ch in seen:continue
        seen.add(ch)
        print(w,k,ch)
        if ch[1]%4:
            x=p.matkerint(g-e(42))
            G=mat(read(IN/'u3sat.json')['G'])
            print('fixed',len(x),p.factor(det(gram(x,G))))
            break
    else:continue
    break
print('seen',seen)
