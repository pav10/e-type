"""Order-three and order-seven fixed sections, using the exact rational basis."""
from craig import *
def runone(f,F):
    obj=read(f)
    if obj['norm']<=14 or 'fixed' in obj:return
    a,b,t,c=obj['herm'];E=e(84)
    for x,G,U,W in build_h2(F,obj['herm'],obj['h'],True):
        if x==obj['x']:break
    else:raise AssertionError
    assert G==mat(obj['G'])
    r=int(p.znprimroot(F.m))
    Q=F.gal(r**2)
    g=W**-1*dsum(Q,Q)*W
    assert Z(g) and g**21==E and gram(g,G)==G
    acts=[(7,g**3),(3,g**7)]
    if not t:
        S=W**-1*dsum(F.S,F.S)*W
        if Z(S):acts.extend([(2,S),(-2,-S)])
    infos=[]
    for u,s in acts:
        T=p.matkerint(s-E)
        d=gram(T,G)
        R=p.qflllgram(d,1)
        z=gram(R,d);names=[u,len(T),det(d)]
        if len(T)<32:
            r1,w,Y=p.qfminim(z,14,1)
            if not r1:infos.append(names+[None]);continue
            y=Y[0]
        else:
            h,y=short(z,14,30)
            if h>14:infos.append(names+['?']);continue
            y=col(y)
        v=T*R*y
        val=int(q(v,G))
        assert 0<val<=14
        infos.append(names+[val])
        obj.update(norm=val,vector=list(map(int,v)),via='fixed')
        break
    obj.update(fixed=infos)
    say(f.stem,obj['norm'],[(j[0],j[3]) for j in infos])
    mkout(f,obj)
if __name__=='__main__':
    for m,r in [(43,43),(49,7)]:
        F=Cyclo(m,r)
        for f in sorted((OUT/'craig84').glob(str(m)+'-*.json')):runone(f,F)
