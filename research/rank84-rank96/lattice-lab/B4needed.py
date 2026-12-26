from verify_local7 import *
def necessary():
    m=np.arange(7)
    u=np.zeros((2401,7),np.int64);u[:,3:]=np.arange(2401)[:,None]//(7**np.arange(4))%7
    v=np.zeros((343,7),np.int64);v[:,4:]=np.arange(343)[:,None]//(7**np.arange(3))%7
    ok=np.zeros((2401,343),bool)
    for r in [m]+[(a-m)%7 for a in range(7)]:
        for k in [-1,1]:
            # k is the action on x. Conjugation on the order-four operator has sign -k.
            iu=~(np.diff(u[:,r]+k*u,n=3,axis=1)%7).any(axis=1)
            iv=~(np.diff(v[:,r]-k*v,n=4,axis=1)%7).any(axis=1)
            ok[iu,:]|=iv
    return ok.ravel()
def table():
    bad=read(OUT/'B4rest.json')
    ok=necessary()
    good=[]
    counts=Counter()
    for c,v in bad:
        w=np.array(v)[ok[v]]
        if len(w):
            good.append([c,w.tolist()])
            counts[len(w)]+=1
    say('possible',ok.sum(),'misses after',len(good),sum(len(v)for c,v in good),'dist',counts)
    mkout(OUT/'B4needed.json',good)
    for c,v in bad:
        f=OUT/'B4res'/(''.join(map(str,c))+'.txt')
        if not f.exists():continue
        M=[-1-int(s)for s in f.read_text().splitlines()if s.startswith('-')]
        if M:say(c,len(M),np.array(M)[ok[M]][:10])
if __name__=='__main__':table()
