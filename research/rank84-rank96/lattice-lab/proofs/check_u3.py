"""Elementary verification in the degree-112 permutation model. Python 3.9+."""
import json, math
from pathlib import Path
if not __debug__:raise RuntimeError('Run without -O')
v,perms=json.loads(Path(__file__).with_name('permutation112.json').read_text())
n=len(v);id0=tuple(range(n));assert n==112
gens=[tuple(j-1 for j in a) for a in perms]
assert all(tuple(sorted(a))==id0 for a in gens)
def prod(a,b):return tuple(a[j] for j in b)
def det(A):
    A=[list(row) for row in A];p=1;d=1
    for j in range(len(A)-1):
        if not A[j][j]:
            u=next((i for i in range(j+1,len(A)) if A[i][j]),None)
            if u is None:return 0
            A[j],A[u]=A[u],A[j];d=-d
        t=A[j][j]
        for i in range(j+1,len(A)):
            for k in range(j+1,len(A)):
                A[i][k],u=divmod(A[i][k]*t-A[i][j]*A[j][k],p);assert not u
        p=t
    return d*A[-1][-1]
P=[None]*n;P[0]=v
todo=[0]
for i in todo:
    for s in gens:
        col0=[0]*n
        for j,t in enumerate(s):col0[t]=P[i][j]
        if P[s[i]] is None:
            P[s[i]]=col0;todo.append(s[i])
        else:assert P[s[i]]==col0
assert len(todo)==n
assert all(P[i][j]==P[j][i] and sum(a*b for a,b in zip(P[i],P[j]))==288*P[i][j] for i in id0 for j in id0)
def chi(a):
    u,r=divmod(sum(P[i][j] for i,j in enumerate(a)),288);assert r==0
    return u
assert chi(id0)==42
A=[id0];vis=set(A)
for s in A:
    for g in gens:
        r=prod(g,s)
        if r not in vis:
            A.append(r);vis.add(r)
assert len(A)==12096 and sum(chi(a)**2 for a in A)==len(A)
a,b,c=gens
r=prod(prod(a,b),prod(prod(a,b),b))
h=prod(r,r);hh=prod(h,h)
assert prod(h,hh)==id0 and chi(h)==6
# Q = (1 + z^2 h + z h^2) P = U + z V for z^2 + z + 1 = 0.
U=[[x-P[hh[i]][j] for j,x in enumerate(row)] for i,row in enumerate(P)]
V=[[P[h[i]][j]-P[hh[i]][j] for j in id0] for i in id0]
def normdet(ix):
    X=[[U[i][j] for j in ix]+[-V[i][j] for j in ix] for i in ix]
    X+=[[V[i][j] for j in ix]+[U[i][j]-V[i][j] for j in ix] for i in ix]
    return det(X)
ix=[]
for i in id0:
    if normdet(ix+[i]):ix.append(i)
    if len(ix)==12:break
assert len(ix)==12
d=math.isqrt(normdet(ix));assert d**2==normdet(ix)
v=(d&-d).bit_length()-1
assert v%2
print('group',len(A),'degree',chi(id0),'trace of h',chi(h),'columns (zero-based)',ix)
print('det of Q principal minor',d,'2-valuation',v)
