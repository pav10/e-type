"""Classify self-adjoint actions of Z[2*cos(2*pi/9)] on the length-six cubic lattice."""
from itertools import combinations,product,permutations
def enumerate_actions():
    n=6
    E=list(combinations(range(n),2))
    for d in [0,2,4,6]:
        k=(12-d)//2
        for loc in combinations(E,k):
            sizes=[0]*n
            for i,j in loc:sizes[i]+=1;sizes[j]+=1
            if min(sizes)==0 or max(sizes)>3:continue
            if any(sizes[i]>2 for i in range(d)):continue
            if sorted(sizes[:d])!=sizes[:d] or sorted(sizes[d:])!=sizes[d:]:continue
            # Set signs on spanning forest to +1
            comp=list(range(n));rest=[];a=[[0]*n for _ in range(n)]
            for i,j in loc:
                if comp[i]==comp[j]:rest.append((i,j))
                else:
                    comp=[comp[i] if x==comp[j] else x for x in comp]
                    a[i][j]=a[j][i]=1
            if any(comp.count(i)%3!=0 for i in set(comp)):continue
            for v in combinations(range(d),d//2):
                for i in range(d):a[i][i]=2*int(i in v)-1
                for signs in product([1,-1],repeat=len(rest)):
                    for (i,j),z in zip(rest,signs):a[i][j]=a[j][i]=z
                    b=[[sum(u*v for u,v in zip(r,s)) for s in a] for r in a]
                    if all(sum(u*v for u,v in zip(b[i],a[j]))==3*a[i][j]-int(i==j) for i in range(n) for j in range(i,n)):
                        yield len(set(comp)),[row[:] for row in a]
if __name__=='__main__':
    from collections import Counter
    allacts=list(enumerate_actions())
    print(Counter(d for d,a in allacts))
    for d in set(d for d,a in allacts):print(d,next(a for k,a in allacts if k==d))
