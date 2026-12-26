from base import *
from collections import Counter
def detect(A):
    g,j=map(mat,(A['G'],A['J']))
    order,gen=p.qfauto([g,g*(2*j-Kd(A['d'])[1])])
    if int(order)%4:
        return dict(order=int(order))
    v=e(len(g));lis=[v];vis={str(v)}
    for w in lis:
        for y in gen:
            z=w*y
            if str(z) in vis:continue
            vis.add(str(z))
            if z!= -v and z*z==v:
                if p.trace(z)<0:z=-z
                assert gram(z,g)==g and j*z==z*j and p.trace(z)==2
                return dict(order=int(order),U=ml(z))
            lis.append(z)
    raise AssertionError
def main():
    d={}
    for path in sorted(IN.glob('A3-*.json')):
        d[path.stem]=[detect(x) for x in read(path)]
    mkout(IN/'invols.json',d)
    stats=Counter();inc=[]
    for f in (OUT/'tensors').glob('A3-*.json'):
        x=read(f)
        a,i,b,j=x['factors']
        hit='U' in d[a][i]
        stats[hit,x['norm']]+=1
        if not hit and x['norm']>8:inc.append(f.name)
    say(stats,len(inc));mkout(OUT/'review3.json',sorted(inc))
if __name__=='__main__':main()
