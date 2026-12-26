from base import *
def generate(d,m):
    N,t=K=Kd(d)
    path=IN/f'B32-d{d}-m{m}.json'
    if path.exists():return
    start=time.time()
    p(f'P=polcompositum(polcyclo({m}),x^2-{t}*x+{N})[1]')
    if p.poldegree(p('P'))!=32:return
    p(f'P=subst(polredbest(P),x,t);bn=bnfinit(P,1); et=Mod(nfroots(bn.nf,x^2-{t}*x+{N})[1],P)')
    say('d',d,'m',m,'class group',p('bn.cyc'),int(time.time()-start))
    if p('bn.no')>120:return
    raw=p('ideal_lattices(bn,1,[et],4)')
    found=[]
    for v in raw:
        g=v[2];j=v[3][0]
        if not formok(g):continue
        G,J=lll(g,j)
        if count_short(G,2)>0:continue
        assert is_structure(G,J,K)
        found.append(block(G,J,'B32',d=d,cyclo=m))
        if len(found)>=24:break
    mkout(path,found)
    say('ideals',len(raw),'B32',d,m,len(found),int(time.time()-start))
if __name__=='__main__':
    for m in [17,60,48,40,32]:
        for d in map(int,sys.argv[1:]):
            try:
                alarm(100)
                generate(d,m)
            except AlarmInterrupt:say('timeout',d,m)
            finally:cancel_alarm()
