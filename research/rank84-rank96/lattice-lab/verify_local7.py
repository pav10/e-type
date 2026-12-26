"""Recheck the seven-block construction using words supported on five positions."""
from verify_7scalar import *
from itertools import product,combinations
def residues(R):
    f=read(IN/'seven84codes.json')
    G,a,t,Q,D,b,U=[mat(f[k]) for k in ['G','a','t','Q','D','b','U']]
    assert Z(b) and gram(b,G)==G and a*b==b*a and b*b==-1 and b*D==-D*b
    z=(D-1)/2;T=D*b
    C=[b**i*a**j*z**k for i in range(4) for j in range(7) for k in range(3)]
    assert len(set(map(str,C)))==84
    group={str(X**-1*M*X) for X in C for M in (D,T)}
    assert len(group)==8
    # The normalized maps of 2-power order are the two conjugacy classes.
    for X in C:
        assert ((D*X)**128==3**64)==(str(D*X) in group)
    assert T**2==-3 and p.Mod(gram(U,G)-gram(Q,G),7)==0
    Y=arr(U)
    assert not np.any((arr(T)@Y-Y*np.array([2,-2]*6))%7)
    assert not np.any((arr(t)@Y[:,:10]-Y[:,2:])%7)
    assert not np.any((arr(t)@Y[:,10:])%7)
    T7=arr(p.lift(p.Mod(U,7)**-1))
    F=R[:,9:]@T7.T%7
    assert not F[:,:4].any()
    return np.stack([R[:,1:9]]+[(F[:,4:]*np.tile([pow(c,-1,7),c],4))%7 for c in (1,2,3)])
def local(R,S,W):
    ok=np.zeros((1024,343),bool)
    counts=Counter()
    assert W.shape[1]==7 and W.min()>=0 and W[:,0].max()<1024 and W[:,1].max()<343 and W[:,2:].max()<7*len(R)
    m=np.arange(5)
    for j in range(0,len(W),4096):
        a=W[j:j+4096];h=a[:,2:,None]%7;ids=a[:,2:]//7
        n=R[ids,0].sum(axis=1)
        assert n.min()>0 and n.max()<112 and not np.any(n%14)
        counts.update((n//7).tolist())
        c=a[:,0,None]//4**m%4
        v=a[:,1]
        u=np.zeros(c.shape,dtype=np.int64)
        u[:,3]=v%7;u[:,4]=v//7%7
        y=np.zeros(c.shape,dtype=np.int64);y[:,4]=v//49
        Z=S[c,ids]
        A,B,C,D=[Z[:,:,k:k+2] for k in range(0,8,2)]
        D=(D+h*C+4*h*h*B+6*h*h*h*A)%7
        C=(C+h*B+4*h*h*A)%7
        B=(B+h*A)%7
        D=(D-u[:,:,None]*B*[1,-1]-y[:,:,None]*A)%7
        C=(C-u[:,:,None]*A*[1,-1])%7
        for k,X in enumerate((A,B,C,D)):
            # Extend by two zero entries and check the four degree conditions.
            for d in range(4-k):assert not np.any(((m**d)@X)%7)
        ok[a[:,0],a[:,1]]=True
    say('local witnesses',ok.sum(),'norms',counts,'min coverage by coloring',ok.sum(axis=1).min())
    return ok
def charts():
    z=np.arange(7**7,dtype=np.int64)
    u=np.zeros((2401,7),np.int64);u[:,3:]=np.arange(2401)[:,None]//(7**np.arange(4))%7
    v=np.zeros((343,7),np.int64);v[:,4:]=np.arange(343)[:,None]//(7**np.arange(3))%7
    for i,j in combinations(range(7),2):
        h=((j-i)*(np.arange(5)-5)+i)%7
        b=u[:,h]
        r=(b@[-1,3,-3,1,0])%7+7*((b@[-3,8,-6,0,1])%7)
        s=49*((v[:,h]@[1,-4,6,-4,1])%7)
        yield h,((r[:,None]+s).reshape(-1)).astype(np.int16)
def orbits():
    seen=set()
    for x in product(range(4),repeat=7):
        if x in seen:continue
        for a in range(1,7):
            for b in range(7):seen.add(tuple(x[(j*a+b)%7] for j in range(7)))
        yield np.array(x)
    assert len(seen)==4**7
def verify_global(ok):
    chart=list(charts());stats=Counter();bad=[]
    for x in orbits():
        cases=[(int(x[h]@(4**np.arange(5))),y) for h,y in chart]
        cases.sort(key=lambda t:-ok[t[0]].sum())
        a,y=cases[0];ix=np.flatnonzero(~ok[a,y])
        for a,y in cases[1:]:
            if not len(ix):break
            ix=ix[~ok[a,y[ix]]]
        if len(ix):bad.append((x.tolist(),ix.tolist()))
        stats[len(ix)]+=1
    say('seven-coordinate affine orbits',sum(stats.values()),stats,'first misses',[(a,len(b),b[:4])for a,b in bad[:4]])
    return bad
def supplement(R,S,W,x,missing):
    assert W.shape[1]==8 and W.min()>=0 and W[:,0].max()<7**7 and W[:,1:].max()<7*len(R)
    m=np.arange(7)
    ids=W[:,1:]//7;h=W[:,1:,None]%7
    n=R[ids,0].sum(axis=1)
    assert n.min()>0 and n.max()<112 and not np.any(n%14)
    U,V=W[:,0]//343,W[:,0]%343
    u=np.pad(U[:,None]//7**m[:4]%7,[(0,0),(3,0)])[:,:,None]
    v=np.pad(V[:,None]//7**m[:3]%7,[(0,0),(4,0)])[:,:,None]
    Z=S[x[None,:],ids]
    A,B,C,D=[Z[:,:,k:k+2] for k in range(0,8,2)]
    D=(D+h*C+4*h*h*B+6*h*h*h*A)%7
    C=(C+h*B+4*h*h*A)%7
    B=(B+h*A)%7
    D=(D-u*B*[1,-1]-v*A)%7
    C=(C-u*A*[1,-1])%7
    for k,X in enumerate((A,B,C,D)):
        for j in range(4-k):assert not np.any(((m**j)@X)%7)
    covered=np.zeros(7**7,dtype=bool)
    for a in range(1,7):
        for b in range(7):
            y=(a*m+b)%7
            if np.array_equal(x[y],x):
                covered[343*restrict(3,y)[U]+restrict(4,y)[V]]=True
    assert covered[missing].all()
    return Counter((n//7).tolist())
def main():
    assert __debug__
    R=short_vectors(io.BytesIO(gzip.decompress((IN/'short7.txt.gz').read_bytes())))
    S=residues(R)
    with np.load(IN/'support7.npz',allow_pickle=False) as z:
        ok=local(R,S,z['local'].astype(np.int64))
        bad=verify_global(ok)
        assert len(bad)==15
        counts=Counter()
        for x,missing in bad:
            W=z['c'+''.join(map(str,x))].astype(np.int64)
            counts+=supplement(R,S,W,np.array(x),missing)
        say('All remaining patterns checked. Extra witnesses',counts)
if __name__=='__main__':main()
