from seven84 import *
from functools import lru_cache
from itertools import combinations
import math
def ctcoordinates():
    a,t,U,G=model()
    D=p.matdiagonal([1]*12)
    M=p.matconcat([p.Mat([e(12)[i+1],-e(12)[i]-e(12)[i+1]]) for i in range(0,12,2)])
    D=1+2*M
    assert D*D==-3 and gram(D,G)==3*G and Z(D*G**-1) and a*D==D*a
    def column(s):
        K=p.lift(p.matker(p.Mod(D-s,7)))
        return next(x for x in K if p.Mod(t**5*x,7)!=0)
    u,v=column(2),column(-2)
    B=p.Mat([t**k*v for k in range(6)])
    A=p.Mat([t**k*u for k in range(6)])
    v=p.lift(-p.Mod(B,7)*p.Mod(tr(A)*G*B,7)**-1*e(6)[5])
    Y=p.Mat([u,v]);U=p.lift(p.Mod(p.matconcat([t**k*Y for k in range(6)]),7))
    h=p.lift(p.Mod(gram(U,G),7))
    assert all(int(h[i,j])==int(i+j==11)*(1 if (i%2+i//2)%2==0 else 6) for i in range(12) for j in range(12))
    return a,t,U,G,D
def arr(m):return np.array(m.python(),np.int64)
def reps(j,bound,save=True):
    p.allocatemem(1800000000,silent=True)
    a,t,Q,G,D=ctcoordinates()
    Y=p.mathnf(p.matconcat([p.Mat(list(Q)[2*j:]),7*e(12)]))
    Y*=p.qflllgram(gram(Y,G),1)
    H=gram(Y,G)
    n=int(p.qfminim(H,bound,1)[0])
    say('vectors',n)
    W=p.qfminim(H,bound,n//2)[2];assert len(W)==n//2
    L=arr(Y*W)
    x=np.column_stack([L,-L]);del L
    nn=(x*(arr(G)@x)).sum(axis=0)
    R=arr(p.lift(p.Mod(Q,7)**-1))
    C=R@x%7
    assert not np.any(C[:2*j,:])
    Z=C[2*j:]
    J=(Z[0]!=0)&(Z[2]==0)|(Z[0]==0)&(Z[1]!=0)&(Z[3]==0)
    Z=Z[:,J];N=nn[J]
    z=np.column_stack([N,Z.T,x[:,J].T])
    if save:np.savetxt(OUT/f'seven84-{j}-{bound}.txt',z,fmt='%d')
    return N,Z,x[:,J]
def describe():
    N,K,X=reps(2,50)
    for i in range(12,32,2):
        Z=K[:,N==i]
        print(i,Z.shape[1],Counter(((Z[0]*Z[1])%7).tolist()),Counter(np.count_nonzero(Z[:2],axis=0).tolist()))
    pairs={}
    for u,v,n in zip(K[0],K[1],N):
        pairs[u,v]=min(pairs.get((u,v),999),int(n))
    print([[pairs.get((i,j),0) for j in range(7)] for i in range(7)])
if __name__=='__main__':describe()
