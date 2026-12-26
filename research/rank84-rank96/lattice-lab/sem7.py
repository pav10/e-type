from twin7 import *
from functools import lru_cache
T,Y=[mat(read(IN/'B4data.json')[k])for k in ('T','Y')]
def generators():
    U2=next(x for x in N[2] if x*T==T*x and np.array_equal(leading(x),4*np.eye(2)))
    assert U2*b==b*U2 and U2**3==1 and U2*D==D*U2
    Z=(D-1)/2
    assert Z**3==1
    for g in [U2,Z,b,T,D]:
        c=next(i for i in range(1,7)if g*a==a**i*g)
        X=arr(p.lift(p.Mod(Y,7)**-1*g*Y))
        assert np.array_equal(X,np.kron(np.diag([pow(c,k,7)for k in range(6)]),leading(g))%7)
    return U2,Z
def fixed(x):
    V=p.matkerint(x-1);R=gram(V,G)
    V*=p.qflllgram(R,1)
    return V,gram(V,G)
if __name__=='__main__':
    u,z=generators()
    for k in range(3):
        X=u*z**k
        V,R=fixed(X)
        H=p.lift(p.Mod(Y,7)**-1*V)
        say('fixed',k,R,'det',det(R),'min',mv(R),'res',H)
        say('norms',list(p.qfrep(R,18,1)))
