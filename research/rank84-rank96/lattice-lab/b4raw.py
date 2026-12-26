from verification_base import *
from functools import lru_cache
from etype.core import bkz_shortest
import numpy as np
def arr(A):return np.array(A.python(),np.int64)
@lru_cache(1)
def refs():
    d=read(IN/'B4data.json');G=mat(read(IN/'seven84codes.json')['G'])
    def diag(n):return G if n==1 else dsum(G,diag(n-1))
    return diag(7),np.array(d['Y'],np.int64),np.array(d['C'],np.int64)
def poly(u,v,w,j):
    I=np.eye(2,dtype=np.int64);B=np.array([[0,-1],[1,0]],np.int64)
    return np.array([I,0*I,u*B,v*I,(w*B-4*u*u*I)%7,(j*I+u*v*B)%7])
def basis(C,code,i4=0,j5=0,r=2):
    G,Y,cols=refs()
    u=np.array([0]*3+[code//(7**k)%7 for k in range(3,7)])
    v=np.array([0]*4+[code//(7**k)%7 for k in range(3)])
    w=[0]*5+[i4%7,i4//7]
    V=np.zeros((7,12,42-r*(r+1)),np.int64)
    for i,c in enumerate(C):
        H=poly(u[i],v[i],w[i],j5 if i==6 else 0)
        offset=0
        for t in range(r,6):
            P=np.zeros((6,2,2),np.int64)
            P[t:]=cols[int(c)]@H[:6-t]
            L=Y@P.reshape(12,2)
            for k in range(t+1):
                V[i,:,offset:offset+2]=L*pow(i,k,7)
                offset+=2
    return mat((V.reshape(84,-1)%7).tolist())
def test(c,h,k=0,j5=0,r=2,bs=24):
    D=refs()[0];K=basis(c,h,k,j5,r)
    M=p.mathnfmodid(K,7)
    L=gram(M,D)/7
    assert is_even(L) and det(L)==3**42*7**(2*r*(r+1))
    U=p.qflllgram(L,1);L=gram(U,L);M*=U
    n,i=min((int(L[i,i]),i)for i in range(84))
    if n<16:x=M[i]
    else:
        n,y=bkz_shortest(L,block=bs,target=14,input_coords=True)
        x=M*col(y)
    assert q(x,D)==7*n
    return n,list(map(int,x))
if __name__=='__main__':
    p.allocatemem(1200000000,silent=True)
    for j in [29157,53856]:
        for k in [2,1,0]:
            t=time.time()
            n,w=test('0000000',j,r=k)
            say(j,k,n,round(time.time()-t,3))
