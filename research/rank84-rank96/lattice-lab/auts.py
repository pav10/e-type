from aut_types import Target,survivors,D_ODD
from etype.theta import extremal_theta
from base import *
D_ODD[0]=True
for n,l in [(84,3),(96,1),(28,3),(32,1),(12,3),(48,1)]:
    f,m=extremal_theta(n,l)
    t=Target(str(n),n,l,n//2 if l==3 else 0,m,m,f,f)
    L=survivors(t); ans={}
    for (q,a,b,s),kF in L.items():
        ans.setdefault(q,{})
        ans[q].setdefault(b,[]).append([s,kF])
    print(n,{q:sorted(r) for q,r in ans.items()})
    mkout(OUT/f'prime-types{n}.json',ans)
