"""Verify the isolated Coxeter–Todd obstruction, ordinary table G=U3(3)."""
from pathlib import Path
from collections import Counter
import json
import sys

root=Path(__file__).resolve().parent
data=json.loads((root/'compression.json').read_text())
def perm(a):
    assert sorted(a)==list(range(1,29))
    return bytes(x-1 for x in a)
def mul(x,y):
    return bytes(x[i] for i in y)
def inv(x):
    return bytes(x.index(i) for i in range(28))
I=bytes(range(28))
gens=list(map(perm,data['generators']))
def orbit(x,actions):
    seen={x}
    queue=[x]
    for v in queue:
        for f in actions:
            u=f(v)
            if u not in seen:
                seen.add(u)
                queue.append(u)
    return seen
G=orbit(I,[lambda x,g=g:mul(g,x)for g in gens])
assert len(G)==6048
p=perm(data['p'])
P=orbit(I,[lambda x:mul(x,p)])
assert p in G and len(P)==7
left=G.copy()
cl={}
for x in sorted(G):
    if x not in left:continue
    C=orbit(x,[lambda u,g=g:mul(inv(g),mul(u,g))for g in gens])
    k=(len(C),len(orbit(I,[lambda u:mul(x,u)])))
    for z in C:cl[z]=k
    left-=C
assert not left
sys.path.insert(0,sys.argv[1])
from screen import parse_groups
g=next(a for a in parse_groups(Path(sys.argv[1])/'core-tables.log') if a[0]=='U3(3)')
keys=list(zip(g[4],g[3]))
assert Counter(cl.values())==Counter({k:keys.count(k)*k[0]for k in keys})
def character(idx):
    c=next(r[2]for r in g[5] if r[0]==idx)
    pairs=dict(zip(keys,c))
    assert [pairs[k]for k in keys]==c
    return {v:pairs[k]for v,k in cl.items()}
terms=[(m,perm(x))for m,x in data['terms']]
assert all(x in G and (m%7==0 or mul(inv(x),mul(p,x)) in P) for m,x in terms)
for ids,goal in [([3],2),([8,9],0)]:
    f=character(ids)
    residual=terms+[(-goal,I)]
    tests=[(a,[mul(t,inv(x)) for t in P],[mul(t,x) for t in P]) for a,x in residual]
    norm=sum(a*b*f[mul(u,v)]for a,X,_ in tests for b,_,Y in tests for u in X for v in Y)
    assert norm==0
    print('GAP rows',ids,'operator scalar',goal,'49 times squared error',norm)
normal=Path(sys.argv[2])/'normalizer.log'
assert not any(z[:3]==[0,6,6] for z in json.loads(normal.read_text()[2:]))
print('Excluded G rows 3^6,8,9 and H rows 5^3,6^3,12')

baseline = json.loads((Path(sys.argv[2])/"candidates.json").read_text())
excluded = {
    "U3(3)": {((3,),6), ((8,9),1)},
    "U3(3).2": {((5,),3), ((6,),3), ((12,),1)},
}
remaining = {}
for group, rows in baseline.items():
    remaining[group] = [
        row for row in rows
        if {(tuple(orbit),m) for orbit,m in row["components"]} != excluded[group]
    ]
    assert len(remaining[group]) == len(rows)-1
assert list(map(len,remaining.values())) == [48,231]
if len(sys.argv)>3:
    Path(sys.argv[3]).write_text(json.dumps(remaining,separators=(",",":"))+"\n")
