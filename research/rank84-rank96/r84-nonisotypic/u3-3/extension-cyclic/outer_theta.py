import sys, json, collections
import os; R=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..','')
sys.argv=['x',R+'reference']; sys.path.insert(0,R+'u3-3/lattice-tests')
from quaternion_theta import possibilities, limits
ORD=[1,-1,0,0,1,-1,0,2,-2,3,-3,0,3,-3,0,0]; BR=[1,-1,0,0,1,-1,0,3,-3]
res=json.load(open(R+'u3-3/extension/restriction-results.json'))
src=json.load(open(R+'u3-3/final-candidates.json'))
ext=[k for k in src if len(src[k])==231][0]
cache={}
def ok(rank,a,s):
    k=(rank,a,s)
    if k not in cache:
        cache[k]= (a,s) in set(limits(rank)) and any(True for _ in possibilities(rank,a,s))
        print('theta',k,cache[k],flush=True)
    return cache[k]
out=[]; tot=keep=0
for row in res['mixed']:
    mult=[0]*16
    for labels,m in row['components']:
        for i in labels: mult[i-1]=m
    chi=sum(m*x for m,x in zip(mult,ORD)); rb=(84-chi)//2; ra=84-rb
    good=[]
    for q in row['quotients']:
        beta=sum(m*x for m,x in zip(q['extension'],BR)); a=(42-beta)//2
        an=min(a,rb-a); ap=min(42-a,ra-42+a)
        tot+=1
        if a<0 or a>rb or 42-a>ra: ss=[]
        else: ss=[s for s in range(rb%2,min(ra,rb)+1,2) if ok(rb,an,s) and ok(ra,ap,s)]
        if ss: keep+=1; good.append(dict(extension=q['extension'],outer_rank=rb,outer_3_exponent=a,outer_gluing=ss))
    out.append(dict(index=row['index'],components=row['components'],outer_negative_rank=rb,quotients=good))
    print('ROW',row['index'],'rank',rb,'kept',len(good),'of',len(row['quotients']),flush=True)
print('TOTAL',tot,'->',keep,'rows left',sum(1 for r in out if r['quotients']))
json.dump(out,open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'outer-results.json'),'w'),indent=1)
