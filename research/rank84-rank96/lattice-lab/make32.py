"""Construct even unimodular rank 32 with an integral action by the imaginary quadratic order."""
from base import *
from etype.core import split_primes,neighbour,random_vec
from etype.search import ideal_family
def getE(d):
    path=IN/f'E8-d{d}.json'
    K=Kd(d)
    if not path.exists():
        found=[]
        for m in (5,8,12):
            for G,J in ideal_family(K,m):
                if len(G)==8 and formok(G) and reprclass(G,J,K,found):assert is_structure(G,J,K)
        mkout(path,[block(G,J,'E8',d=d) for G,J in found])
    return read(path)
def sample(d,runs,n,seed=33):
    K=Kd(d);random.seed(seed)
    Es=getE(d);say('d',d,'E8',len(Es))
    if not Es:return
    start=time.monotonic()
    path=IN/f'B32-d{d}-s{seed}.json'
    if path.exists():return
    prs=[v for v in split_primes(K,200) if v[0]>2][:4]
    found=[];fails=0
    for i in range(runs):
        if i%40==0:
            ep=random.choices(Es,k=4)
            G=dsum(*(mat(h['G']) for h in ep));J=dsum(*(mat(h['J']) for h in ep))
        nb=neighbour(G,J,K,random_vec(32),random.choice(prs),scale=d)
        if nb is None:continue
        G,J=nb
        if count_short(G,2)>0:continue
        assert formok(G) and is_structure(G,J,K) and Z(J)
        found.append(block(G,J,'B32',d=d,step=i))
        if len(found)>=n:break
    mkout(path,found)
    say('B32 d',d,'found',len(found),'steps',i,'time',round(time.monotonic()-start,2))
if __name__=='__main__':
    for d in map(int,sys.argv[1:]):sample(d,220,12)
