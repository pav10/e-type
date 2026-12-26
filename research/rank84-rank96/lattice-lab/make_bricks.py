"""Sample odd Hermitian unimodular genera, preserve all qualifying small factors encountered."""
from base import *
from etype.core import split_primes, neighbour,random_vec
from collections import Counter,defaultdict
def survey(d,r,samples,cap=50,seed=32):
    K=Kd(d);rand=random.Random(seed);random.seed(seed)
    assert d==disc(K) and p.isfundamental(-d)
    path=IN/f'A{r}-d{d}-s{seed}.json'
    if path.exists():return
    start=time.monotonic()
    prs=split_primes(K,125)[:6]
    G,J=standard(r,K); counts=Counter()
    seen=defaultdict(list);found=[]
    best=0
    for j in range(samples):
        nb=neighbour(G,J,K,random_vec(2*r),rand.choice(prs))
        if nb is None:continue
        G,J=nb
        m=mv(G);best=max(best,m);counts[m]+=1
        if m < {3:6,7:8,2:4,4:6}[r]:continue
        k=int(count_short(G,m))
        if not reprclass(G,J,K,seen[m,k],both=False):continue
        assert is_even(G) and is_structure(G,J,K) and det(G)==d**r
        found.append(block(G,J,'A'+str(r),d=d,m=m,k=k,step=j))
        if len(found)>=cap: break
    mkout(path,found)
    say('A',r,'d',d,'found',len(found),'hist',dict(counts),'best',best,'time',round(time.monotonic()-start,2))
if __name__=='__main__':
    for d in map(int,sys.argv[3:]): survey(d,int(sys.argv[1]),int(sys.argv[2]))
