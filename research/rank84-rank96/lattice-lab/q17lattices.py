from q17flags import *
from etype.core import bkz_shortest
from functools import lru_cache
@lru_cache(1)
def common():
    G,z,y,O,B,r,h=module()
    pi=z-1
    assert Z((pi**8)**-1*O[2])
    for v in e(32):
        Z0=p.Mat([pi**j*u for j in range(16) for u in [v,O[1]*v]])
        if det(Z0)%17:break
    Q=p.lift(p.Mod(Z0,17)**-1)
    D=p.Mod(O[1],17)
    assert gram(O[2],G)==17*G
    return G,diag(G,3),diag(z,3),diag(y,3),diag(Q,3),O,diag(pi,3)
def tensor(P):
    _,G,z,y,Q,O,_=common()
    m=len(P)
    den=int(p.denominator(P))
    PP=p.numerator(P) if den==1 else den*P
    def vector(a):return sum(x*y for x,y in zip(a,O))
    # Column blocks in the lattice M tensor Lambda.
    def column(v):return tr(p.matconcat([tr(vector(v[4*j:4*j+4])) for j in range(3)]))
    return p.matconcat([column(v) for v in PP])/den
def basis(i):
    f=info()[i]
    path=OUT/'q17states';path.mkdir(exist_ok=True)
    filename=path/f'base{i}.json'
    if filename.exists():
        f=read(filename)
        return mat(f['X'])/f['d']
    _,G,z,y,Q,O,_=common()
    P=mat(f['P'])/f['den']
    d=f['den']
    Y=tensor(P)
    X=p.mathnf(Y*d,4)[0]/d
    assert abs(p.matdet(X))==1
    H=gram(X,G)
    assert is_even(H)
    K=p.qflllgram(H,1)
    X*=K
    a=X**-1
    assert Z(a*z*X) and Z(a*y*X) and Z(a*Y)
    mkout(filename,dict(X=ml(d*X),d=d))
    return X
def Fmatrix(B):
    u=B%17;v=B//17
    A=np.zeros((2*len(B),2*len(B.T)),np.int64)
    A[::2,::2]=u;A[::2,1::2]=-v;A[1::2,::2]=v;A[1::2,1::2]=u-v
    return A%17
def constraints(u,j):
    # W = <u> for the first j levels, W perp on the next j.
    i=np.flatnonzero(u)[0]
    assert u[i]==1
    A=np.eye(3,dtype=np.int64);A[:,i]=((-(u%17))%17+17*((-u//17)%17)) # column overwritten below
    A[:,i]=(-(u%17))%17+17*((-(u//17))%17)
    a=Fmatrix(A[np.arange(3)!=i])
    b=Fmatrix(bar[u][None,:])
    W=np.zeros((6*j,96),np.int64)
    for l in range(j):
        pos=[32*i+2*l+h for i in range(3) for h in (0,1)]
        W[4*l:4*l+4,pos]=a
        W[4*j+2*l:4*j+2*l+2,np.array(pos)+2*j]=b
    return W
@lru_cache(8)
def space(i,j):
    _,G,z,y,Q,O,pi=common()
    X=basis(i)
    T=pi**(-j)*X
    R=17*gram(T,G)
    assert is_even(R)
    A=arr(p.lift(p.Mod(Q*X,17)))
    return R,A,T
def build(i,j,h,red=True):
    R,A,T=space(i,j)
    if j:
        W=constraints(L[h],j)@A%17
        H=p.lift(p.matker(p.Mod(mat(W.tolist()),17)))
        assert len(H)==96-6*j
        K=p.mathnf(p.matconcat([H,17*e(96)]))
    else:K=e(96)
    G=gram(K,R)/17
    assert is_even(G) and det(G)==1
    if red and j:
        U=p.qflllgram(G,1)
        G=gram(U,G);K*=U
    return G,K
def verify(i,j,h,x):
    R,A,T=space(i,j)
    assert not j or not np.any(constraints(L[h],j)@A@np.array(x)%17)
    n=q(col(x),R)/17
    assert n in [2,4,6,8]
    return int(n)
def test(i,j,h,save=False):
    a=time.time()
    G,K=build(i,j,h)
    t=time.time()
    _,G0,z,y,Q,O,pi=common()
    X=space(i,j)[2]*K
    assert gram(X,G0)==G
    if save:
        v=X**-1
        assert Z(v*z*X) and Z(v*y*X)
    n,x=bkz_shortest(G,block=34,loops=5,target=8,input_coords=True)
    Y=K*col(x)
    if n<=8:assert verify(i,j,h,list(map(int,Y)))==n
    say(i,j,h,n,'build',round(t-a,3),'verify',round(time.time()-t,3),'lll',min(int(G[k,k]) for k in range(96)))
    if save:mkout(OUT/'q17states'/f'lattice{i}-{j}-{h}.json',dict(G=ml(G),K=ml(K),v=x,norm=n))
    return n
if __name__=='__main__':
    p.allocatemem(1200000000,silent=True)
    for i in map(int,sys.argv[1:]):
        for j in range(5):
            test(i,j,0,True)
