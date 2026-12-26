"""Verify and compress the explicit P48 graph witnesses."""
from h0prep import *
from collections import Counter
def post():
    data=read(IN/'h0-T.json')
    d=read(IN/'P48.json')
    G,C=mat(d['G']),mat(data['C'])
    T=closure([arr(C**-1*mat(t)*C) for t in d['gensT']],np.eye(48,dtype=np.int64))
    assert len(T)==12
    tplus=[next(g for g in T if np.array_equal(g%2,np.array(t))) for t in data['T']]
    return G,C,tplus
def scan(path=OUT/'h0matched.txt'):
    G,C,T=post()
    F=np.load(IN/'h0-full.npy')
    Q=arr(G)
    J=arr(C)
    K=np.array([arr(C*mat(t.tolist())**-1) for t in T],np.int64)
    X1=np.loadtxt(path,np.int64,ndmin=2)
    X2=np.loadtxt(OUT/'h0eight.txt',np.int64,ndmin=2)
    X=np.vstack([X1,X2])
    jj,kk,nn=X[:,:3].T
    assert len(set(jj))==len(X)
    P=X[:,3:51]@J.T
    V=(K[kk]@X[:,51:,None])[...,0]
    a=np.sum((P@Q)*P,axis=1)
    assert np.all(a[:len(X1)]==6) and np.all(a[len(X1):]==8)
    say('norm pairs',Counter(zip(map(int,a),map(int,nn))))
    assert np.all((a+nn<=16)&(a+nn>0))
    assert np.all(np.sum((V@Q)*V,axis=1)==nn)
    assert np.all((F[jj]@P[:,:,None]-V[:,:,None])%2==0)
    left=sorted(set(range(len(F)))-set(jj))
    say('verified',len(jj),'remaining',len(left),left)
    out={int(j):[x.tolist(),y.tolist()] for j,x,y in zip(jj,P,V)}
    mkout(PR/'h0witnesses.json',out);mkout(IN/'h0remaining.json',left)
def go():
    G,s,H,T,I=getdata()
    F=np.load(IN/'h0-full.npy')
    mats=[decode(z) for z in []]
    W=read(IN/'h0W.json')
    X=np.array(W['P'],np.uint8)
    ts=closure(np.array(W['T'],np.uint8),np.eye(8,dtype=np.uint8),True)
    R=list(reps())
    for i in read(IN/'h0left.json'):
        f,k=R[i];ident=np.eye(8,dtype=np.uint8)
        double=[u@f@v&1 for u in ts for v in ts]
        inv=any(np.array_equal(t@t&1,ident) for t in double)
        cent=any(np.array_equal(t@X&1,X@t&1) for t in double)
        swap=any(np.array_equal((t@X@t@X)&1,ident) for t in double)
        say(i,k,'invol',inv,'H',cent,'semiswap',swap)
if __name__=='__main__':scan()
