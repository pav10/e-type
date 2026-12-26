from shadow84 import *
from verify_odd import gamma_power
from collections import Counter
def limits(r):
 for s in range(r%2,r+1,2):
    for a in range(r//2+1):
        if gamma_power(r)*2**s*3**a>=16**r:yield a,s
@lru_cache(None)
def matrix(r,b,kind):
    n=30
    B=list(eta_lists(r,b,2 if kind else 0,n));assert B
    seq=[(h,j) for h in range(4) for j in range(8)]
    if not kind:seq.extend((h,j) for h in [2,3] for j in range(9,n,2))
    M=p.Mat([col([row[h][i] for row in B]) for h,i in seq])
    if kind:M=p.matconcat([M,p.Mat(list(map(col,extra(r,b))))])
    idx=[int(i)-1 for i in p.matindexrank(M)[1]]
    assert len(idx)==len(B),(r,b,kind,len(idx),len(B))
    inv=p.Mat([M[i] for i in idx])**-1
    A=inv*M
    non=[i for i in range(len(A)) if i not in idx]
    rest=p.Mat([A[i] for i in non])
    test=p.Mat([col([row[h][i] for row in B]) for h in range(4) for i in range(8,n)])
    return idx,non,len(A),rest,inv*test
def ok(r,a,s,kind,info=False):
    b=a%2
    idx,non,m,rest,test=matrix(r,b,kind)
    u=p(3)**((a-b)//2);v=p(2)**((s-r)//2)
    signs=[(1,1),(1,-1),(-1,1),(-1,-1)]
    tags=[(0,0),(2,0),(-2,0),(0,2),(0,-2)] if kind else [()]
    pfs=[];labs=[]
    for i,j in signs:
      for h,k in product(tags,repeat=2):
        c=[p(1),i*u,j*v,u*v]
        t=([1/c[x//8] if x<32 and x%8==0 else 0 for x in range(m-4*kind)]+[q/u for q in h]+list(k))
        pfs.append(t);labs.append((c,h,k))
    F=p.Mat([col([y[i] for i in idx]) for y in pfs])
    if non:
        X=tr(rest)*F
        valid=[j for j,w in enumerate(X) if all(w[i]==pfs[j][h] for i,h in enumerate(non))]
    else:valid=range(len(labs))
    if not valid:return []
    good=[]
    for j in valid:
        c,h,k=labs[j]
        w=tr(test)*F[j];q=len(w)//4
        D=[[w[q*i+x]*z for x in range(q)] for i,z in enumerate(c)]
        if any(v<0 or v%2 for x in D for v in x):continue
        if any(x>y or (s==r and x<y) for i in range(2) for x,y in zip(D[2+i],D[i])):continue
        good.append((list(map(str,c)),h,k))
    return good
def run():
    total=Counter()
    for r in range(1,43):
        if not list(limits(r)):continue
        for kind in ([0,1] if r<=37 else [0]):
            for a,s in limits(r):
                z=ok(r,a,s,kind)
                if z:say('OPEN',r,a,s,kind,len(z),z[:2])
                total[kind]+=1
        say('checked',r,len(list(limits(r))))
    say(total)
if __name__=='__main__':run()
