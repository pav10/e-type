"""Seven-neighbour incidence calculations in the fixed rank-28 quaternion genus.

A state is (G f_i, lambda, j) for i modulo seven.  G=-sum(G f_i).
Only PARI's standard qfminim and qflllgram are used on these rank-28 forms.
"""
from q43 import *
from time import perf_counter
import hashlib
from collections import namedtuple
N=28
NWORDS=9*N*N
RECSIZE=NWORDS*2
Int=np.int64
def arr(M):return np.asarray(M.python(),dtype=Int)
def pariM(V):return p.matrix(*V.shape,V.ravel().tolist())
def dump(V):
    assert abs(V).max()<32768
    return V.astype('<i2').tobytes()
def load(s):
    return np.frombuffer(s,dtype='<i2').reshape((9,N,N)).astype(Int)
def initial():
    Q,F,A,D=prep(*start());W=np.array(list(map(arr,F+[A,D])))
    assert np.array_equal(-W[:7].sum(axis=0),arr(Q))
    return W
mu=np.stack([arr(x) for x in prod7])
nu=np.array([BETAINV[i:]+BETAINV[:i] for i in range(7)])
def scale(V,idx):return np.einsum('i,ijk->jk',nu[idx],V[:7])
def lifts(H,A):
    # Pull back the eight isotropic lines from the hyperbolic Hermitian
    # plane over F49 at the selected prime above 7.
    S=p.Mod(pariM(H),7)
    piv=[int(i)-1 for i in p.matindexrank(S)[1]]
    assert len(piv)==4
    h=H[np.ix_(piv,piv)]%7
    B=arr(p.lift(p.Mod(pariM(h),7)**-1))@H[piv]%7
    R=B@A[:,piv]%7
    assert not np.any((R@B-B@A)%7)
    x=next(v for v in vec4 if v@h@v%7)
    v=R@x%7
    U=arr(p.lift(p.matker(p.Mod(pariM(np.stack([x@h,v@h])),7)))).T
    y=next(z for z in (U[0],U[1],U[0]+U[1]) if z@h@z%7)
    T=np.stack([x,v,y,R@y%7],axis=1)
    s=T.T@h@T%7
    a,b,c,d=s.diagonal().tolist()
    assert not np.any(s-np.diag(s.diagonal())) and a*b*c*d%7 and (a*d-b*c)%7==0
    q=b*pow(a,-1,7)%7
    M=arr(p.lift(p.Mod(pariM(T),7)**-1))@B%7
    i,j=grids
    ix=(a+c*i*i+d*j*j)%7==0
    i=i[ix];j=j[ix]
    assert len(i)==8
    Z=np.stack((i,-q*j,j,i),axis=1).reshape(-1,2,2)
    return (M[2:]-Z@M[:2])%7
vec4=tuple(np.eye(4,dtype=Int))+tuple(x+y for i,x in enumerate(np.eye(4,dtype=Int)) for y in np.eye(4,dtype=Int)[:i])
grids=np.mgrid[0:7,0:7].reshape(2,-1)
def reduced(X,B):
    H=X.T@B@X
    assert np.all(H%7==0)
    L=arr(p.qflllgram(pariM(H//7),1))
    return X@L
def child_fast(V,H,sub,idx):
    Z=pariM(sub)
    K=p.lift(p.matker(p.Mod(Z,7)))
    W=p.mathnf(p.matconcat([K,7*e(N)]),4)[0]
    X=reduced(arr(W),H)
    XI=pariM(X)
    Y=arr(7*XI**-1)
    assert np.array_equal(Y@X,7*np.eye(N,dtype=Int))
    f0=np.einsum('ij,ikl->jkl',mu[idx],V[:7])
    assert max(np.max(np.abs(X)),np.max(np.abs(Y)))<10**5
    assert np.max(np.abs(f0))<10**6
    Z=np.concatenate((X.T@f0@X,Y@V[7:]@X))
    assert not np.any(Z%7)
    return Z//7
def parent_points(V,H,idx):
    # The 7-scaled form is integral and even. An odd cutoff gives a
    # strict gap from the largest desired norm. Only integral witnesses
    # of norm 2 or 4 in one of the eight neighbours are retained.
    L=arr(p.qflllgram(pariM(H),1))
    B=L.T@H@L
    r,_,x=p.qfminim(pariM(B),29,18000)
    assert 0<int(r)==2*len(x)
    X=arr(x)
    norm=(X*(B@X)).sum(axis=0)
    assert np.all((0<norm)&(norm<=28)&(norm%2==0))
    valid=norm%14==0
    W=L@X[:,valid]
    assert np.max(abs(W))<100000
    t=(V[:7]@W*W).sum(axis=1)
    T=mu[idx].T@t
    assert not np.any(T%14)
    T//=14
    assert np.all(-T.sum(axis=0)==norm[valid]//14)
    return W,T
wt=np.array([32**i for i in range(7)],np.int64)
encoder=np.stack([np.roll(wt,i) for i in range(7)])
def sig0(T):
    assert np.max(abs(T))<16
    return encoder@(T+16)
def sig(t):
    # Rotate the seven period coordinates and compare the sorted lists.
    q=np.sort(t,axis=1)
    i=np.argmin(q[:,0])
    choices=np.flatnonzero(q[:,0]==q[i,0])
    if len(choices)>1:i=min(choices,key=lambda x:q[x].tolist())
    key=hashlib.blake2b(q[i].astype('<i8',copy=False).tobytes(),digest_size=16).digest()
    return key,q,i
def easy_sigs(V,H,Z,W,T,flags):
    U=sig0(T)
    out=[]
    for r,ix in enumerate(flags):
        if not np.any(ix):
            out.append((b'',0,0));continue
        u=U[:,ix]
        k,Q,i=sig(u)
        # A nontrivial order-seven stabilizer forces the entire multiset
        # to be invariant by one cyclic shift. Singleton rays restrict
        # any additional involutory symmetry lifting conjugation.
        need=np.array_equal(Q[0],Q[1])
        if not need:
            y=np.argsort(u[0])
            z=u[0,y]
            mask=z[1:]!=z[:-1]
            inds=y[np.r_[True,mask]&np.r_[mask,True]]
            if len(inds)>1:
                X=W[:,ix][:,inds]
                x=X[:,0]@H
                need=not np.any(((x@X)!=0)&((x@V[7]@X)!=0))
            else:need=True
        out.append((k,int(need),len(Q[0])))
    return out
def children(V,j):
    H=scale(V,j)
    sub=lifts(H,V[7])
    W,T=parent_points(V,H,j)
    cond=np.all((sub@W)%7==0,axis=1)
    assert np.all(np.isin(cond.sum(axis=0),[1,8]))
    return easy_sigs(V,H,sub,W,T,cond),sub,H
def direct(V):
    B=-V[:7].sum(axis=0)
    r,_,x=p.qfminim(pariM(B),5,12000)
    if not r:return b'',None,None
    assert int(r)==2*len(x)
    W=arr(x)
    T=(V[:7]@W*W).sum(axis=1)
    assert not np.any(T%2) and np.all(np.isin(T.sum(axis=0),[-2,-4]))
    return sig(sig0(T//2))[0],W,T//2
def bench(n):
    rng=random.Random(1248)
    v=initial()
    ti=perf_counter();t=np.zeros(4);nc=0
    for k in range(n):
        i=rng.randrange(7);j=rng.randrange(8)
        a=perf_counter()
        z,s,h=children(v,i)
        b=perf_counter()
        v=child_fast(v,h,s[j],i)
        c=perf_counter()
        key,W,T=direct(v)
        d=perf_counter()
        assert key==z[j][0]
        assert np.array_equal(load(dump(v)),v)
        nc+=sum(r[1] for r in z)
        t+=[b-a,c-b,d-c,perf_counter()-d]
    say(n,t/n,'special',nc,'/',8*n,'total',perf_counter()-ti)
if __name__=='__main__':bench(int(sys.argv[1]))
