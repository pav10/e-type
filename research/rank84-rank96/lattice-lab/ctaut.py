from ctpolar import *
def fullaut():
    G=hexa()[0]
    say('begin',flush=True) if False else say('begin')
    u,h=p.qfauto(G)
    say(u,len(h))
    mkout(IN/'CTaut.json',dict(gens=list(map(ml,h)),order=int(u)))
def gens():
    W=vec(12)
    a=read(IN/'CTaut.json')
    return [(W@np.array(g).T%2)@(1<<np.arange(12)) for g in a['gens']]
def orbs():
    D=read(IN/'CTdeep.json')
    gs=gens()
    ix={tuple(sorted(q)):i for i,q in enumerate(D)}
    perm=[]
    for g in gs:
        perm.append([ix[tuple(z)] for z in np.sort(g[D],axis=1)])
    seen=set();out=[]
    for i in range(len(D)):
        if i in seen:continue
        seen.add(i);L=[i]
        for j in L:
            for h in perm:
                if h[j] not in seen:
                    seen.add(h[j]); L.append(h[j])
        say('orbit',i,len(L),read(IN/'CTaut.json')['order']//len(L));study(i)
        out.append([i,L])
    mkout(IN/'CTorbs.json',out)
if __name__=='__main__':fullaut();orbs()
