"""Apply the repository's existing check to a completed batch, retaining better witnesses."""
import sys, json
from pathlib import Path
sys.path.insert(0,'.')
from etype.core import pari as p, bkz_shortest

for arg in sys.argv[1:]:
    path = Path(__file__).parent/(arg+'.json')
    cases=json.loads(path.read_text())
    for key,item in cases.items():
        a=item['gram']
        n=len(a)
        target=14 if n==84 else 8
        if item['norm'] <= target: continue
        print(arg,key,'previous',item['norm'],flush=True)
        g=p.matrix(n,n,[t for row in a for t in row])
        norm,x=bkz_shortest(g,block=50,target=target,input_coords=True)
        assert 0 < norm == sum(x[i]*sum(t*y for t,y in zip(r,x)) for i,r in enumerate(a))
        print(arg,key,'found',norm,flush=True)
        if norm < item['norm']:
            item.update(norm=norm,vector=x)
            path.write_text(json.dumps(cases,separators=(',',':')))
