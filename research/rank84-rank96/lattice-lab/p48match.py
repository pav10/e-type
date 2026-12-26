"""Match norm-(6,10) candidates in a P48n glue via the specific Leech cosets."""
from p48pairs import *
import numpy as np
def intarr(A):
    return np.asarray(ml(A),dtype=np.int64)
def parity_keys(V):
    return (1<<np.arange(24,dtype=np.int64))@(V&1)
def init_min(H):
    D=intarr(p.qfminim(H,4,98280)[2])
    D=np.column_stack([D,np.zeros(24,dtype=np.int64)]);K=parity_keys(D)
    assert len(set(K))==98281
    ix=np.argsort(K)
    return D[:,ix],K[ix]
def find_pair(M,u,C,G,H,A,small):
    w=M*u
    x0=col(w[:24]);y0=col(w[24:])
    if int(q(y0,H))%4!=2:return
    x0=p.lift(p.Mod(x0,2));y0=p.lift(p.Mod(y0,2))
    # Each odd Leech coset has one pair of norm six. Also request the norm tens.
    Y=lifts(H,y0,10,2,2000)
    if not Y:return
    R=lifts(H,A*y0,6,2,1)
    if not R:return
    r=R[0];assert q(r,H)==6
    ys=p.Mat(Y);ht=H*r
    z0=2*intarr(p.Mat(x0))+intarr(A*ys)
    V,K=small
    for s in (1,-1):
        z=z0-s*intarr(p.Mat(r))
        assert np.all(z%2==0)
        kk=parity_keys(z//2)
        lookup=np.searchsorted(K,kk)
        lookup[lookup==len(K)]=0
        for i in np.flatnonzero(K[lookup]==kk):
            t=col(V[:,lookup[i]].tolist());y=Y[int(i)]
            for eps in (1,-1):
                y2=s*r+2*eps*t
                if q(y2,H)+q(y,H)>20:continue
                x=(y2-A*y)/2
                v=C*col(list(x)+list(y))
                assert Z(v) and p.Mod(M*u-C**-1*v,2)==0
                assert q(v,G) in (6,10)
                return v
def run(names):
    G,H,A,C=coord();t0=time.monotonic()
    pool=[col(a) for a in read(IN/'p48mins.json')]
    small=init_min(H)
    for i in names:
        path=OUT/'glue'/f'H-{i}.json';rec=read(path)
        if rec['norm']<=8:continue
        f=mat(read(IN/'glue-H.json')[i]['f'])
        M=p.lift(p.Mod(C**-1*f,2));start=time.monotonic()
        for j,u in enumerate(pool):
            assert q(u,G)==6
            v=find_pair(M,u,C,G,H,A,small)
            if v is not None:
                w=col(list(u)+list((v-f*u)/2))
                assert Z(w)
                m=int(q(w,mat(rec['G'])))
                assert 0<m<=8
                say('match',i,j,m,round(time.monotonic()-start,2))
                rec.update(norm=m,vector=list(map(int,w)),method='Leech coset pair',pair=[list(map(int,u)),list(map(int,v))])
                mkout(path,rec)
                break
            if j in (20,80):say('tried',i,j,round(time.monotonic()-start,2))
        else:say('open',i,len(pool))
    say('elapsed',round(time.monotonic()-t0,2))
if __name__=='__main__':run(list(map(int,sys.argv[1:])) or list(range(34)))
