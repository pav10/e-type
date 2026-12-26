"""(8,8) incidence tests inside the P48n x P48n graph glue."""
from p48match import *
def odd82(H,A,C,x0,y0,D,K):
    Y=lifts(H,y0,6,2,1)[0]
    Z=lifts(H,A*y0,6,2,1)[0]
    for sig in [1,-1]:
        t=x0-(sig*Z-A*Y)/2
        assert Zint(t)
        b=colbits(t)
        for sw in (False,True):
            h=colbits((A-1)*t) if sw else b
            j=np.searchsorted(K,h)
            if j>=len(K) or K[j]!=h:continue
            r=col(D[:,j].tolist())
            for eps in (1,-1):
                y,z=(Y+2*eps*r,sig*Z) if sw else (Y,sig*Z+2*eps*r)
                if q(y,H)+q(z,H)!=16:continue
                x=(z-A*y)/2
                if p.Mod(x-x0,2)!=0:continue
                return C*col(list(x)+list(y))
def Zint(v):return p.denominator(v)==1
def colbits(v):return sum((int(x)&1)<<i for i,x in enumerate(v))
def sample(G,H,A,C,rnd):
    while True:
        b=col([rnd.randrange(2) for _ in range(24)])
        if q(b,H)%4==2:break
    y=lifts(H,b,6)[0]
    u=lifts(H,A*y,10,2,14)
    z=rnd.choice([z for z in u if q(z,H)==10])
    x=(z-A*y)/2
    v=C*col(list(x)+list(y))
    assert Zint(v) and q(v,G)==8
    return v
def run(i=23,n=40000):
    rng=random.Random(3481)
    G,H,A,C=coord();small=init_min(H)
    d=read(IN/'P48.json')
    T1,T2,T3=map(mat,d['gensT'])
    autos=[e(48),T1,T1*T2,T2*T1]
    path=OUT/'glue'/f'H-{i}.json';rec=read(path)
    f=mat(read(IN/'glue-H.json')[i]['f'])
    M=[(t,p.lift(p.Mod(C**-1*t*f,2))) for t in autos]
    ti=time.monotonic();tests=0
    for j in range(n):
        v=sample(G,H,A,C,rng)
        for t,m in M:
            c=m*v;x0=col(c[:24]);y0=col(c[24:])
            if q(y0,H)%4!=2:continue
            tests+=1
            y=odd82(H,A,C,x0,y0,*small)
            if y is None:break
            u=t**-1*y
            w=col(list(v)+list((u-f*v)/2))
            assert Zint(w) and q(w,mat(rec['G']))==8 and q(u,G)==8
            say('match',j,tests,round(time.monotonic()-ti,2))
            rec.update(norm=8,vector=list(map(int,w)),method='(8,8)',pair=[list(map(int,v)),list(map(int,u))])
            mkout(path,rec);return
        if j%100==0:say('sample',j,tests,round(time.monotonic()-ti,2))
if __name__=='__main__':run()
