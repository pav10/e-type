from p48match import *
def more(names):
    G,H,A,C=coord()
    pool=[col(a) for a in read(IN/'p48mins.json')]
    T=[mat(t) for t in read(IN/'P48.json')['gensT']]
    small=init_min(H);ti=time.monotonic()
    for i in names:
        fam='scalar' if i<0 else 'H';path=OUT/'glue'/f'{fam}-{abs(i)}.json';rec=read(path)
        if rec['norm']<=8:continue
        f=mat(read(IN/f'glue-{fam}.json')[abs(i)]['f'])
        for t,g in [(T[0],e(48)),(T[1],T[0]),(T[0],T[1]),(e(48),T[0]),(T[0]*T[1],T[1])]:
            M=p.lift(p.Mod(C**-1*t*f,2))
            for j,u0 in enumerate(pool):
                u=g*u0
                v=find_pair(M,u,C,G,H,A,small)
                if v is None:continue
                v=t**-1*v
                w=col(list(u)+list((v-f*u)/2))
                assert Z(w)
                m=int(q(w,mat(rec['G'])))
                assert 0<m<=8
                say('match',i,j,m,round(time.monotonic()-ti,2))
                rec.update(norm=m,vector=list(map(int,w)),method='Leech coset pair',pair=[list(map(int,u)),list(map(int,v))])
                mkout(path,rec)
                break
            else:continue
            break
        else:say('open',i)
if __name__=='__main__':more(list(map(int,sys.argv[1:])) or list(range(34)))
