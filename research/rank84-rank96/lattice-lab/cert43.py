from craig import *
def binparams():
    K=(11,1); u=binreps(43)
    def form(p0):
        a,b,t,c=p0
        return herm_to_z([[(a,0),(b,t)],[(b+t,-t),(c,0)]],K)
    cand=[]
    for a in range(1,9):
        for h,j in product(range(a),repeat=2):
            b,t=rootsign(h,a),rootsign(j,a)
            num=3+b*b+b*t+11*t*t
            if num%a:continue
            pp=[a,b,t,num//a];A,J=form(pp)
            T=A*(2*J-1)
            sub=p.qfminim(A,2*a-1,1)
            if sub[0]:
                x=sub[2][0]
                assert q(x,A)<2*a
                cand.append(dict(par=pp,vector=list(map(int,x))))
                continue
            for dest in u:
                B,H=form(dest)
                for s in (1,-1):
                    R=p.qfisom([A,T],[B,s*B*(2*H-1)])
                    if R==0:continue
                    R=next(r for r in [R,tr(R),R**-1,tr(R**-1)] if gram(r,A)==B and J*r==r*(H if s==1 else (e(4)-H)))
                    assert gram(R,A)==B and J*R==R*(H if s==1 else (e(4)-H))
                    cand.append(dict(par=pp,index=u.index(dest),change=ml(R)))
                    break
                else:continue
                break
            else:raise AssertionError
    mkout(PR/'binary43.json',dict(types=u,checks=cand))
    say(len(cand),'raw forms')
    return u
def certify():
    pars=binparams();F=Cyclo(43,43);ww=[]
    for j,h in product(range(len(pars)),range(11)):
        for x,G,U,W in build_h2(F,pars[j],-h,True):
            f=OUT/'craig84'/('-'.join(map(str,[43]+pars[j]+[-h,x]))+'.json')
            y=read(f)
            assert y['G']==ml(G) and 0<y['norm']<=14
            v=43*W*col(y['vector'])
            assert Z(v) and q(col(y['vector']),G)==y['norm']
            ww.append([j,h,x,y['norm'],list(map(int,v))])
        say(j,h,len(ww))
    assert len(ww)==110
    mkout(PR/'vectors43.json',ww)
if __name__=='__main__':certify()
