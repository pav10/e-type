from pathlib import Path
from collections import Counter
import json
def load(f):
    return [json.loads(r[2:]) for r in Path(f).read_text().replace(chr(92)+chr(10),'').splitlines() if r.startswith('@@')]
def readtest():
    b=json.load(open('outputs/brauer84.json'))
    p=load('logs/r84last.log')
    q=load('logs/brauers.log')
    D={tuple(e):r for e,r in p}
    for x,y in zip(b,q):
        if x['order']%5==0 or x['seven']:continue
        e=y[0]
        yield x,D[tuple(e)],y[1],y[2] if y[1] else []
def remaining():
 for x,g,U,J in readtest():
    if not all(q!=2 or f==0 or 36<=f<=48 for q,f in g):continue
    if not all(q!=3 or f==0 or 22<=f<=48 for q,f in g):continue
    if x['status'] in ('dimension','fixed'):continue
    if any(q==2 and f in [36,48] for q,f in g) and U:
        ok=[]
        for t in x['splits']:
            def valid(z):
                q,w=z;n=sum(i*c[2] for i,c in zip(w,U));k=sum(i*c for i,c in zip(w,t))
                return q!=2 or n not in (36,48) or k*2==n
            if all(valid(j) for j in J):ok.append(t)
        if not ok:continue
    yield x,g,U,J
if __name__=='__main__':
 r=list(remaining());print(len(r),Counter(x['status'] for x,*_ in r))
 print(Counter(x['name'] for x,*_ in r))
 for x,g,U,J in r[:4]:print(x['name'],x['i'],g,x['dimensions'],x['splits'][:3])
