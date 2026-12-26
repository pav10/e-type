from q17N import *
GAP0=0
def kpair(G,R):
    n,_,A=p.qfminim(G,22,5000)
    assert 2*len(A)==n
    V=arr(A).T
    H=arr(G)
    nr=((V@H)*V).sum(axis=1)
    lo=min(nr)
    X=V[nr<=20]
    J=np.stack([(X@H@arr(b)@V.T)for b in R])
    assert np.abs(J).max()<256
    labels=np.abs(np.array([1,1024,1024**2,1024**3],np.int64)@J.reshape(4,-1))
    return (tuple(sorted(Counter(nr.tolist()).items())),np.sort(np.sort(labels.reshape(len(X),-1),axis=1).copy().view(dtype=f"V{8*len(V)}").reshape(-1)).tobytes())
def gather():
    t=time.time();H,R,_=initial()
    X=read(IN/'q17N.json');s=[]
    for v in X:
        P=mat(v['P'])/v['den'];s.append(kpair(mat(v['G']),[P**-1*a*P for a in R]))
    say('keys',len(s),len(set(s)),Counter(Counter(s).values()),'time',time.time()-t)
if __name__=='__main__':gather()
