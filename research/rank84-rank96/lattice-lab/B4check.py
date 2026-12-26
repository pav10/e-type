from verify_local7 import *
R=np.loadtxt(OUT/'B4short.txt',np.int64)
S=R[:,1:].reshape(len(R),4,8).transpose(1,0,2)
W=np.loadtxt(OUT/'B4local.txt',np.int64)
def B(x):return np.stack([-x[:,:,1],x[:,:,0]],axis=2)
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
        D=(D-u[:,:,None]*B[:,:,::-1]*[-1,1]-y[:,:,None]*A)%7
        C=(C-u[:,:,None]*A[:,:,::-1]*[-1,1])%7
        for k,X in enumerate((A,B,C,D)):
            # Extend by two zero entries and check the four degree conditions.
            for d in range(4-k):assert not np.any(((m**d)@X)%7)
        ok[a[:,0],a[:,1]]=True
    say('local witnesses',ok.sum(),'norms',counts,'min coverage by coloring',ok.sum(axis=1).min())
    return ok

ok=local(R,S,W)
bad=verify_global(ok)
mkout(OUT/'B4rest.json',bad)
say('misses',len(bad),sum(len(b)for a,b in bad))
