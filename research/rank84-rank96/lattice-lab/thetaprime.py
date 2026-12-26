from base import *
from etype.theta import extremal_theta
def rows(N,k,s,T=20):
    chi=1 if s%2==0 else (-1)**k*N
    m=p.mfinit([N,k,chi],4)
    W=p.mfatkininit(m,N)
    M=p.mfcoefs(m,T)
    d=len(M)
    if chi==1:F=(-1)**(k//2)*p(N)**((s-k)//2)
    elif chi>0:F=(-1)**(k//2)*p(N)**((s-k+1)//2)
    else:F=(-1)**((k+1)//2)*p(N)**((s-k)//2)
    assert abs(F*W[2]-p('I')**k*p(N)**((s-k)/p(2)))<1e-6
    B=M*W[1]*F
    assert B[0,0].type()!='t_POLMOD'
    return [tr(M)[i] for i in range(T+1)],[tr(B)[i] for i in range(T+1)]
def linear(N,k,s):
    A,B=rows(N,k,s)
    d=len(A[0]);C=p.Mat(A[:5]+B[:d-5])
    if p.matdet(C)==0:print('singular');return
    Y=C**-1
    print('d',N,k,s,d)
    for T in [A,B]:
        for a in T[:10]:
            w=Y*a
            print([w[0]+(w[5] if d>5 else 0)]+list(w[6:]),end=" ")
        print()
    f=extremal_theta(96,1,12)[0];print([x%N for x in f])
if __name__=='__main__':
    for N,k,s in [(7,6,10),(7,9,11),(7,9,13),(7,12,12),(11,8,8),(13,6,7)]:linear(N,k,s)
