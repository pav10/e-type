"""Further tests on faithful mixed characters of PSL(2,7) and PGL(2,7)."""
from collections import Counter
import json
from pathlib import Path
import sys
from screen import parse_groups, screen

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

source = Path(sys.argv[1] if len(sys.argv)>1 else "tables.log")
out = Path(sys.argv[2] if len(sys.argv)>2 else "candidates.json")
groups = list(parse_groups(source))
assert [g[1] for g in groups] == ["L3(2)", "L3(2).2"]
def tagged(tag):
    return [json.loads(line[2:]) for line in source.read_text().splitlines()
            if line.startswith(tag)]
D = tagged("##")
assert len(D)==2 and D[0]==[[1,0,0,0],[0,1,0,0],[0,1,0,0],[1,0,1,0],[0,0,0,1],[0,1,1,0]]
ct6 = set(map(tuple, tagged("%%")[0]))
assert len(ct6)==46 and {x for x,_,_ in ct6}=={-6,-3,0,3,6,12}
print("Coxeter-Todd cyclic-six trace triples",len(ct6))
print("Stages: original, positive seven-fixed rank, projective base, projective full, cubic, cyclic-six")
answers = {}
for index,group in enumerate(groups):
    rows=group[5]
    assert all(tag==1 for _,tag,_,_ in rows)
    labels=[ids[0] for ids,_,_,_ in rows]
    assert labels==([1,2,4,5,6] if not index else [1,2,3,4,6,7,8,9])
    count=[0]*6
    result=[]
    for row in screen(group)["survivors"]:
        count[0]+=1
        mult={ids[0]:m for ids,m in row["components"]}
        vector=[mult.get(j,0) for j in labels]
        if index:
            p,q,a,h,d1,d2,r,s=vector
            t,b,d,k=p+q,2*h,d1+d2,r+s
        else:
            t,a,b,d,k=vector
        base=[t,a,b,d,k]
        trace=[sum(m*x[2][j] for m,x in zip(vector,rows))
               for j in range(len(group[3]))]
        assert trace[:5]==[84,t-2*a+2*b-d,t+d-k,t+2*a-d,t-a-b+k]
        assert (84+6*trace[4])//7==t+d+2*k
        if not t+d+2*k:
            assert a+b==14 and a*b>0
            continue
        count[1]+=1
        assert t+d+2*k==12 and t+k==a+b
        z=b-t
        if z<0: continue
        count[2]+=1
        if index:
            col=[p,q,s-h+p,r-h+q,h-q,h-p,d2,d1]
            ordinary=[p,q,a,h,h,d1,d2,r,s]
        else:
            col=[t,a,z,d]
            ordinary=[t,a,a,b,d,k]
        assert [sum(v*w for v,w in zip(col,line)) for line in D[index]]==ordinary
        if min(col)<0:continue
        count[3]+=1
        if k==1:continue
        count[4]+=1
        if index:
            assert trace[5:7]==[p-q+d1-d2+2*(r-s),p-q+d1-d2-r+s]
            if tuple([trace[2],trace[5],trace[6]]) not in ct6:continue
        count[5]+=1
        result.append(vector)
    assert count==([293,286,105,105,92,92] if not index else [5449,5446,1453,655,573,223])
    assert len(set(map(tuple,result)))==count[-1]
    answers[group[1]]={"row_labels":labels,"multiplicities":sorted(result)}
    print(group[1],count)
    if index:
        restricted=Counter((p+q,a,2*h,d1+d2,r+s) for p,q,a,h,d1,d2,r,s in result)
        iso=(0,0,0,12,0)
        assert set(restricted)<={iso}|set(map(tuple,answers["L3(2)"]["multiplicities"]))
        print("Distinct base restrictions",len(restricted),"including",restricted[iso],
              "extension characters over the isotypic base",iso)
    else:
        print("By degree-eight multiplicity",sorted(Counter(v[-1] for v in result).items()))
out.write_text(json.dumps(answers,separators=(",",":"))+"\n")
