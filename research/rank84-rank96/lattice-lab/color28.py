from verification_base import *
from itertools import product
import gzip,numpy as np
def arr(X):return np.array(X.python(),np.int64)
def inverse(M):
    return ((M[::-1,::-1].T*np.array([[1,-1],[-1,1]],np.int64))*pow(int(M[0,0]*M[1,1]-M[0,1]*M[1,0])%7,-1,7))%7
def mkcolors():
    f=read(IN/'B4data.json')
    C=np.array(f['colors'],np.int64)
    def lines(v):
        k=(v[:,0]!=0)
        inv=np.array([0,1,4,5,2,3,6])
        return np.where(k,v[:,1]*inv[v[:,0]]%7,7)
    X=np.array([inverse(g)for g in C])
    L=np.array([sorted(lines(g.T))for g in X])
    d={tuple(z):i for i,z in enumerate(L.tolist())}
    assert len(d)==28
    group=[];seen=set()
    for a,b,c,d0 in product(range(7),repeat=4):
        if (a*d0-b*c)%7==0:continue
        A=np.array([[a,b],[c,d0]])
        h=tuple(d[tuple(sorted(lines(x.T)))]for x in (A@X%7))
        if h in seen:continue
        group.append([int((a*d0-b*c)%7)]+list(h));seen.add(h)
    assert len(group)==336
    return C,X,np.array(group,np.int32)
def short():
    f=read(IN/'B4data.json')
    Y=mat(f['Y'])
    R=np.loadtxt(gzip.open(IN/'short7.txt.gz'),np.int64)
    V=R[:,9:]@arr(p.lift(p.Mod(Y,7)**-1)).T%7
    assert not np.any(V[:,:4]) and np.max(R[:,0])<=50
    return R,V[:,4:].copy()
def init():
    C,X,group=mkcolors()
    R,V=short()
    group.tofile(OUT/'c28group.bin')
    # low-coordinate half-norm records in the Y basis
    np.column_stack([R[:,0]]+[(V.reshape(-1,2)@x.T%7).reshape(-1,8)for x in X]).astype(np.uint8).tofile(OUT/'c28short.bin')
    say('ready')
if __name__=='__main__':init()
