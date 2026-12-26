"""Audit the GAP output against every row of the original character list.
With a filename argument also compare a fresh run of verify_screen84.g.
"""
from collections import Counter
from itertools import product
from pathlib import Path
import csv,json,re,sys
data=Path(__file__).resolve().parent/'inputs'
def source():
    rows=[]
    for row in (data/'r84g_filter84.txt').read_text().splitlines():
        if not row.startswith('@@'):continue
        pattern=r'@@ (\w+) (\w+) (.*?) chi_(\d+) m=(\d+) \|G/ker\|=(\d+)'
        x=re.match(pattern,row)
        assert x is not None
        t,b,g,i,m,h=x.groups()
        rows.append([t=='true',b=='true',[g,int(i),int(m),int(h)]])
    assert Counter((t,b) for t,b,_ in rows)=={(1,1):807,(0,1):484,(0,0):151}
    assert len(set(e[0] for t,b,e in rows if t))==229
    assert len(set(e[0] for t,b,e in rows if not t and b))==99
    assert len(set(e[0] for t,b,e in rows))==294
    assert [e for _,_,e in rows]==json.loads((data/'r84all.g').read_text().strip()[5:-2])
    return rows
def audit(log):
    lines=Path(log).read_text().replace('\\\n','').strip()
    assert lines.endswith('DONE')
    return [json.loads(l[2:]) for l in lines.splitlines() if l.startswith('@@')]
def valid(U):
    assert sum(x*m for x,m,*_ in U)==84
    for y in product(*(range(m+1) for _,m,*_ in U)):
        if sum(v[0]*i for v,i in zip(U,y))!=42:continue
        if all(i==y[v[2]-1]==y[v[3]-1] and (not v[4] or i%2==0) for v,i in zip(U,y)):return True
    return False
def check(e,t):
    g,i,m,h=e
    name=t[0]
    if name=='five':assert h%5==0
    elif name=='seven':assert h%343==0
    elif name=='prime':
        p,L=t[1:]
        assert h%p==0
        allowed={2:set(range(85)),3:set(range(85)),7:{0,12},11:{4},43:{0}}
        assert p not in allowed or set(L)-allowed[p]
    elif name=='two':assert any(u!=0 and (u<36 or u>48) for u in t[1])
    elif name=='three':assert any(u!=0 and (u<22 or u>48) for u in t[1])
    elif name=='brauer':assert not valid(t[1])
    elif name=='fano':assert 0<=t[2]<7*t[1]
    elif name=='six':
        assert h%9==0 and h%27 and h%7==0 and h%49
        assert (6*h)%(9*t[1])==0 and min(t[2])>=26
    elif name=='unitary':
        assert h in [36288,72576] and m==1
        assert set(t[1])==({1,3,6048,12096,18144,36288}|({6,72576} if h==72576 else set()))
    else:raise ValueError((e,t))
    return name
def main(fresh=None,save=False):
    assert __debug__
    rows=source()
    R=audit(data/'screen84.log')
    assert len(rows)==len(R)
    if fresh:assert R==audit(fresh)
    csvrows=[['table','chi','multiplicity','image_order','level3','any_level','reason','details']]
    total=Counter();survivors=Counter()
    for (a,b,e),(u,t) in zip(rows,R):
        assert e==u
        name=check(e,t)
        total[name]+=1
        if a:survivors[name]+=1
        csvrows.append([*map(str,e),str(int(a)),str(int(b)),name,json.dumps(t[1:])])
    assert survivors==dict(five=407,seven=72,two=150,three=9,brauer=92,fano=54,six=17,unitary=6)
    f=data/'screen84.csv'
    if save:
        with f.open('w',newline='') as stream:csv.writer(stream).writerows(csvrows)
    with f.open(newline='') as stream:assert list(csv.reader(stream))==csvrows
    print('Original level-3 passes',sum(survivors.values()),dict(survivors))
    print('All screen rows',sum(total.values()),dict(total))
if __name__=='__main__':main(*sys.argv[1:])
