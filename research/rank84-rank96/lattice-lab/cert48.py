"""Extract the two constituents of each short vector in the 48+48 graph gluings."""
from base import *
from collections import Counter
def save():
    J=read(IN/'P48.json')
    obj={k:J[k] for k in ['G','gensH','gensT','sigma']}
    G=mat(obj['G']);cnt=Counter()
    for name in ['H','scalar']:
        lines=read(IN/f'glue-{name}.json')
        v=[]
        for i,line in enumerate(lines):
            f=mat(line['f'])
            a=read(OUT/'glue'/f'{name}-{i}.json')
            w=col(a['vector'])
            x=col(w[:48]);y=f*x+2*col(w[48:])
            assert 0<q(x,G)+q(y,G)==2*a['norm']<=16
            cnt[(int(q(x,G)),int(q(y,G)))]+=1
            v.append([ml(f),list(map(int,x)),list(map(int,y))])
        obj[name]=v
    mkout(PR/'glue48.json',obj)
    print(cnt)
if __name__=='__main__':save()
