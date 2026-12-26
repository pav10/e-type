from itertools import product, permutations, combinations
from functools import lru_cache

@lru_cache(None)
def det(G):
    if not G:return 1
    return sum((-1)**i*x*det(tuple(r[:i]+r[i+1:] for r in G[1:])) for i,x in enumerate(G[0]) if x)
def adj(G):
    n=len(G)
    return tuple(tuple((-1)**(i+j)*det(tuple(r[:i]+r[i+1:] for r in G[:j]+G[j+1:])) for i in range(n)) for j in range(n))
def norm(G,v):
    return sum(t*sum(a*b for a,b in zip(r,v)) for r,t in zip(G,v) if t)
def enlarge(G,w):
    return tuple(r+(x,) for r,x in zip(G,w))+(w+(4,),)
@lru_cache(None)
def vectors(n,b=1):
    return [v for v in product(range(-b,b+1),repeat=n) if next((x for x in v if x),0)>0]
def grow(G):
    m=len(G)
    d=det(G)
    A=adj(G)
    lower=[0,4,12,32,64,128,243][m+1]
    upper=[0,4,16,64,256,256,243][m+1]
    for w in vectors(m,2)+[(0,)*m]:
        h=4*d-norm(A,w)
        if lower<=h<=upper:
            B=enlarge(G,w)
            if any(norm(B,v+(1,))<4 or norm(B,v+(-1,))<4 for v in vectors(m)):continue
            yield B
def key(G):
    return tuple(G[i][j] for i in range(len(G)) for j in range(i))
def orbit(G):
    m=len(G)
    E=[(i,j) for i in range(m) for j in range(i)]
    for p in permutations(range(m)):
        for s in product([-1,1],repeat=m-1):
            yield tuple(G[p[i]][p[j]]*(s[i-1] if i else 1)*(s[j-1] if j else 1) for i,j in E)
def run():
    levels=[((4,),)]
    counts={2:(3,3),3:(35,12),4:(544,101),5:(5125,684),6:(55,0)}
    for r in range(2,7):
        new=[]
        seen=set()
        n=0
        for G in levels:
            for B in grow(G):
                n+=1
                if r==6:
                    N=sum(norm(B,v)==4 for v in vectors(6))
                    if N>=19:continue
                    if any(norm(B,v)<4 for v in vectors(6,2)):continue
                    N=sum(norm(B,v)==4 for v in vectors(6,2))
                    if N>=19:continue
                    print('case',N,B,flush=True)
                elif key(B) in seen:continue
                else:seen.update(orbit(B))
                new.append(B)
        assert (n,len(new))==counts[r]
        print("Rank",r,"extensions",n,"retained",len(new),flush=True)
        levels=new
    assert not levels
    print("Every eligible rank-six lattice has at least 19 norm-four pairs.")

if __name__=='__main__':
    if not __debug__:raise RuntimeError("Assertions required")
    run()
