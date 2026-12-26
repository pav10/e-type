from p48match import *
def indirect(G,H,A,C,n,seed):
    rng=random.Random(seed)
    for _ in range(n):
        while True:
            y=col([rng.randrange(2) for i in range(24)])
            if int(q(y,H))%4==2:break
        ys=lifts(H,y,6)
        zs=lifts(H,A*y,6)
        assert len(ys)==len(zs)==1
        w=ys[0];z=zs[0]
        for r in (z,-z):
            v=C*col(list((r-A*w)/2)+list(w))
            assert Z(v) and q(v,G)==6
            yield v
def find(names):
    G,H,A,C=coord()
    pairs=indirect(G,H,A,C,1000,603)
    small=init_min(H)
    T=[mat(t) for t in read(IN/'P48.json')['gensT']]
    data=[]
    for i in names:
        fam='scalar' if i<0 else 'H';path=OUT/'glue'/f'{fam}-{abs(i)}.json';rec=read(path)
        if rec['norm']<=8:continue
        f=mat(read(IN/f'glue-{fam}.json')[abs(i)]['f'])
        ops=[(t,p.lift(p.Mod(C**-1*t*f,2))) for t in (e(48),T[0],T[0]*T[1])]
        data.append((i,f,path,ops))
    stamp=time.monotonic()
    for j,u in enumerate(pairs):
        for i,f,path,ops in data[:]:
            if read(path)['norm']<=8:
                data=[d for d in data if d[0]!=i];continue
            for t,M in ops:
                v=find_pair(M,u,C,G,H,A,small)
                if v is None:continue
                v=t**-1*v
                w=col(list(u)+list((v-f*u)/2))
                assert Z(w)
                x=read(path);m=int(q(w,mat(x['G'])))
                assert 0<m<=8
                say('match',i,j,m,round(time.monotonic()-stamp,2))
                x.update(norm=m,vector=list(map(int,w)),method='Leech coset pair',pair=[list(map(int,u)),list(map(int,v))])
                mkout(path,x);data=[d for d in data if d[0]!=i]
                break
        if not data:break
        if j%30==0:say('trial',j,[d[0] for d in data],round(time.monotonic()-stamp,1))
    say('left',[d[0] for d in data])
if __name__=='__main__':find(list(map(int,sys.argv[1:])) or [11,23,32,-1])
