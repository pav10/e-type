"""Necessary condition from the two nonsingular subquotients of L/3L."""
from charprep import *
from itertools import product
def admissible_splits(U):
    # Frobenius and duality orbits on the constituents, counted over an algebraic closure.
    comps=[]
    for i in range(len(U)):
        if any(i in v for v in comps):continue
        s=[i]
        for j in s:
            for k in U[j][3:5]:
                if k-1 not in s:s.append(k-1)
        assert all(U[j][2]==U[i][2] for j in s)
        comps.append(s)
    def gen(i,d,l):
        if i==len(comps):
            if d==42:yield list(l)
            return
        c=comps[i];m=U[c[0]][2];a=sum(U[j][1] for j in c)
        alt=any(U[k][5]==-1 for k in c)
        if alt and m%2:return
        for k in range(0,min((42-d)//a,m)+1,2 if alt else 1):
            for j in c:l[j]=k
            yield from gen(i+1,d+k*a,l)
    yield from gen(0,0,[0]*len(U))
def run():
    data=(LOG/'brauers.log').read_text().replace('\\\n','')
    assert data.endswith('DONE\n')
    checks=[json.loads(a[2:]) for a in data.splitlines() if a.startswith('@@')]
    assert [e[0] for e in checks]==[e[2:] for e in screen_input() if e[0]]
    allowed=read(OUT/'prime-types84.json')
    def valid(c,U,gs):
        for q,fix in gs:
            n=sum(i*v[2] for v,i in zip(U,fix))
            k=sum(i*j for i,j in zip(c,fix))
            if not any(k in kk for s,kk in allowed[str(q)].get(str(n),[])):
                return False
        return True
    result=[]
    for raw in checks:
        e=raw[0];U=raw[1];cs=[];splits=[]
        if not U:status='unavailable'
        else:
            assert sum(a[1]*a[2] for a in U)==84
            cs=list(admissible_splits(U))
            splits=[c for c in cs if valid(c,U,raw[2])]
            status='pass' if splits else 'fixed' if cs else 'dimension'
        result.append(dict(name=e[0],i=e[1],m=e[2],order=e[3],status=status,seven=e[3]%343==0,dimensions=[t[1:3] for t in U],splits=splits))
    mkout(OUT/'brauer84.json',result)
    for rows in [result,[r for r in result if not r['seven']]]:
        say(len(rows),Counter(r['status'] for r in rows))
        left=[r for r in rows if r['status'] in ('unavailable','pass')]
        say(len(left),len(set(r['name'] for r in left)),sorted(set((r['order'],r['name']) for r in left),reverse=True)[:12])
if __name__=='__main__':run()
