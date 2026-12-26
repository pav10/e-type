"""Exact multiplicity and local checks for the two SL₂(7) tables."""
import json
import sys
from pathlib import Path
from collections import Counter
from itertools import product

if not __debug__:
    raise RuntimeError("assertions required")

data=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).parent.parent
tables=[json.loads(l[2:]) for l in (data/"core-tables.log").read_text().splitlines() if l.startswith("@@")]
results=json.loads((data/"results.json").read_text())

def group(name):
    tab=next(t for t in tables if t[1]==name)
    out=next(t for t in results if t['table']==name)
    return tab,out['survivors']

G,base=group("2.L3(2)")
H,ext=group("Isoclinic(2.L3(2).2)")
assert G[3]==[1,2,4,3,6,8,8,7,14,7,14]
assert all(r[2][1] in (r[2][0], -r[2][0]) for r in G[5])
assert [r[2][0] for r in G[5] if r[2][1]<0]==[8,24,16]
assert [r[0] for r in G[5] if r[2][0]+6*r[2][7]==0]==[[2,3],[4],[9,10]]
assert [r[0] for r in H[5] if r[2][0]+6*r[2][7]==0]==[[3],[4,5],[11,12,13,14]]
assert [r[0] for r in G[5] if r[2][0]==84]==[]

def ch(t,v):
    vals=[0]*len(t[3])
    for ids,n in v['components']:
        row=next(r for r in t[5] if r[0]==ids)
        assert n%row[1]==0
        vals=[x+n//row[1]*y for x,y in zip(vals,row[2])]
    assert vals[0]==84
    return vals

def fixed_free(t,rows):
    assert {i for i in range(36,49) if i%8==0}=={40,48}
    good=[]
    for row in rows:
        v=ch(t,row)
        pos=(84+v[1])//2
        assert 84-pos in (40,48)
        p=(84+6*v[7])//7
        assert p in (0,12)
        if p==12:
            assert pos//7+(84-pos)//7<12
            continue
        assert pos==36
        good.append(row)
    print(t[1],len(rows),"after fixed-seven test",len(good))
    return good

remaining=fixed_free(G,base)
extension=fixed_free(H,ext)
assert [len(base),len(ext),len(remaining),len(extension)]==[362,2790,7,3]
possible={}
for v in remaining:
    nums={tuple(ids):n for ids,n in v['components']}
    a=nums.get((2,3),0)
    assert nums.get((4,),0)==6-a and nums[(9,10)]==4
    tr=ch(G,v)
    assert tr[2]==12-4*a and tr[5]==tr[6]==2*a
    possible[tuple(tr)]=a
assert set(possible.values())==set(range(7))
extensions={}
for v in extension:
    x=ch(H,v)
    restrictions={possible[tuple(x[k] for k in f)] for f in
                  [(0,1,2,3,4,5,6,7,8,7,8),(0,1,2,3,4,6,5,7,8,7,8)]}
    assert len(restrictions)==1
    extensions[restrictions.pop()]=v['components']
assert set(extensions)=={2,4,6}

# D as a C4-module at 2, with s of order 4 on the positive part
passed=set()
for a in sorted(possible.values()):
    fixed=12
    minus=12-2*a
    assert fixed-minus==2*a
    assert fixed+minus==24-2*a
    shapes=[]
    for n in product(range(13),repeat=4):
        blocks=sum(n)
        if not fixed<=blocks<=12 or sum((i+1)*j for i,j in enumerate(n))!=36: continue
        r=n[2]+2*n[3]
        if not 16<=r<=min(24-2*a,12+2*a): continue
        if n[3]>minus: continue
        shapes.append(n)
    print("a",a,"Jordan counts",shapes)
    if shapes:passed.add(a)
assert passed=={2}
print("Base remaining a=2")
print("Isoclinic remaining",extensions[2])
