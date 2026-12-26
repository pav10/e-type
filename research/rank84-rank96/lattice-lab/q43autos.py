"""Stabilizer weights for quaternion ideal classes with period rotations."""
from q43graph import *
from fractions import Fraction as Fr
def delta0(k):
    b=lam[-k:]+lam[:-k] if k else lam
    Z0=opfast(b)*Lam**-1
    assert Z(Z0)
    x=elm(Z0);assert star(x)==x
    return np.array(x[:7],np.int64)
delta=np.array([delta0(k) for k in range(14)])
def aut(V,other=None,early=False):
    B=-V[:7].sum(axis=0)
    ke,X,T=direct(V)
    assert ke
    vals=list(map(tuple,T.T));ct=Counter(vals)
    j=min(range(len(vals)),key=lambda i:ct[vals[i]])
    x=X[:,j];t=T[:,j]
    def operators(data):
        Gx=-data[:7].sum(axis=0)
        A=data[7];J=data[8]
        G=pariM(Gx)
        Ginv=arr(3*G**-1)
        f=Ginv@data[:7]
        assert not np.any(f%3)
        return f//3,A,J
    def powers(F,A,J,w,k):
        # column i of W is one of the four quaternion basis actions
        A1=A@np.einsum('i,ijk->jk',delta[k],F)
        W=np.stack((w,A1@w,J@w,A1@J@w),axis=1)
        return pariM(np.roll(F,-k,axis=0).__matmul__(W).transpose(1,0,2).reshape(28,28))
    po=operators(V)
    Xinv=powers(*po,x,0)**-1
    if other is not None:
        po=operators(other)
        ke2,X,T=direct(other);assert ke==ke2
        G2=pariM(-other[:7].sum(axis=0))
    else:G2=pariM(B)
    Gb=pariM(B)
    ok=[]
    for k in range(14):
        for i in np.flatnonzero(np.all(T.T==np.roll(t,k),axis=1)):
            Y=powers(*po,X[:,i],k)
            U=Y*Xinv
            if not Z(U):continue
            assert gram(U,G2)==Gb
            ok.append((k,int(i)))
            if early:return ok
    return ok
def scan(start=0,limit=0):
    init_worker()
    infos=read(folder/'progress.json')
    m=max(max(x['cursor'],x['known']) for x in infos.values())
    if limit:m=min(m,limit)
    with (folder/'vertices.bin').open('rb') as f:vv=vertex.iter_unpack(f.read(m*vertex.size))
    marks=folder/'stabs.json'
    table=(read(marks) if marks.exists() else {})
    for i,v in enumerate(vv):
        if i<start or not v[4] or str(i) in table:continue
        if i>=m or (limit and i>=limit):break
        W=state(i)
        assert direct(W)[0]==v[0]
        H=aut(W)
        assert H and 0 in [x[0] for x in H]
        table[str(i)]=H
        if len(table)%25==0:mkout(marks,table)
    mkout(marks,table)
    table={i:h for i,h in table.items() if int(i)<m}
    mass=sum((Fr(14,len(h)) for h in table.values()),start=Fr(14*(m-len(table))))
    deficit=Fr(102729977,6)-mass
    say('stabilizers',len(table),Counter(len(h) for h in table.values()),'cursor',m,'mass',mass,'open',deficit,'per 14',float(deficit/14))
if __name__=='__main__':scan(*map(int,sys.argv[1:]))
