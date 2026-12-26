"""The gluing coordinates C identify P with a pair of Leech lattices."""
from h0orbits import *
from p48pairs import coord
def pack(M):
    X=(M.astype(np.uint64)&1).T
    return X@(np.uint64(1)<<np.arange(len(M),dtype=np.uint64))
def prep():
    G,H,A,C=coord()
    D=C**-1
    h=read(IN/'h0.json')
    L=[]
    for g in h['gens']:
        t=D*mat(g)*C
        a=mat([r[:24] for r in ml(t)[:24]])
        assert t==dsum(a,a) and a*A==A*a and gram(a,H)==H
        L.extend([a,a**-1])
    d=read(IN/'P48.json')
    T=[D*mat(g)*C for g in d['gensT']]
    def row(M):return arr(M).astype(np.uint8)
    U=closure([row(t)%2 for t in T],np.eye(48,dtype=np.uint8),True)
    assert len(U)==6
    def idy(M):
        z=M[24:]
        return z.tobytes()
    sy={idy(t):t for t in U}
    say('last projection count',len(sy))
    vals=tr(p.qfminim(H,4,98280)[2]);assert len(vals[0])==98280
    F=np.load(IN/'h0-full.npy')
    R=row(C);J=row(D)
    M=(J@F@R)&1
    assert np.array_equal(R@M@J&1,F)
    np.save(IN/'h0-pair.npy',M)
    ts=list(sy.values())
    mkout(IN/'h0-T.json',dict(T=[x.tolist() for x in ts],C=ml(C),A=ml(A),L=list(map(ml,L)),H=ml(H)))
    with (IN/'match48.txt').open('w') as f:
        for m in [H,A]+L+[vals]: np.savetxt(f,np.array(ml(m),dtype=np.int64),fmt='%d')
        print(len(ts),len(F),file=f)
        for t in ts:print(*map(int,pack(t)),file=f)
        for t in M:print(*map(int,pack(t)),file=f)
    say('input created',len(M))
if __name__=='__main__':prep()
