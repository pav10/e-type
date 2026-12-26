from verification_base import *
from collections import Counter
from functools import lru_cache
def root(n):
    return p.Mat(list(e(n))[1:]+[-col([1]*n)])
def scalar(A,B):
    return mat([[A[i,j]*B[k,l] for j in range(len(A)) for l in range(len(B))] for i in range(len(A)) for k in range(len(B))])
def normalize(G):
    return G/p.content(G)
def initial():
    z=scalar(e(2),root(16))
    w=scalar(root(2),e(16))
    k=p.Mat([e(16)[3*j%17-1] for j in range(1,17)])
    phi=scalar(e(2),k)
    J=scalar(mat([[1,-1],[0,-1]]),e(16))
    assert z**17==1 and w**3==1 and phi**16==1 and phi*z==z**3*phi and phi*w==w*phi
    assert J**2==1 and J*w==w**2*J and J*z==z*J
    h=w*(1-w*z)
    y=h*phi
    assert y**16==-1 and y*z==z**3*y
    G=scalar(mat([[2,-1],[-1,2]]),17*e(16)-mat([[1]*16 for _ in range(16)]))
    assert gram(z,G)==gram(w,G)==G
    H=normalize(sum(gram(y**i,G) for i in range(16)))
    assert Z(H) and gram(y,H)==gram(z,H)==H
    say('determinant',p.factor(det(H)),'diag',H[0,0])
    for k in range(8):
        a=(z-1)**k
        HH=normalize(gram(a,H))
        if k:say(k,p.factor(det(HH)))
        if det(HH)==1:break
    assert is_even(HH) and det(HH)==1
    M=p.qflllgram(HH,1);G=gram(M,HH);A=a*M
    def mult(v):
        B=p.Mat([v]+[e(32)[0]]*15)
        for j in range(1,16):B[j]=z*B[j-1]
        return p.matconcat([B,w*B])
    # v represents b times 1. The identity has coordinates minus the sum of all z^j.
    # The columns above correspond to (b,zb,...). Normalize by z.
    c=J*h*J
    T=h*phi-c
    K=p.matkerint(T)
    assert len(K)==2
    B=[]
    for u in K:
        D=z*mult(u)*J
        assert D*y==y*D and D*z==z*D and D*w==w**2*D
        assert D*D==(D*D)[0,0]
        B.append(D)
    G0=mat([[int(-p.trace(a*b)/16)for a in B] for b in B])
    R=p.qflllgram(G0,1)
    D=sum(x*u for x,u in zip(R[0],B))
    say('imaginary lattice',gram(R,G0),'D-square',(D*D)[0,0])
    z,y,w,D=[A**-1*q*A for q in (z,y,w,D)]
    assert Z(z) and Z(y) and Z(w) and gram(z,G)==gram(y,G)==gram(w,G)==G
    assert tr(D)*G==-G*D
    say('form',det(G),'diag',G[0,0],'J den',p.denominator(D),'test',p.qfminim(G,3,1)[0])
    mkout(IN/'ns17.json',dict(G=ml(G),z=ml(z),w=ml(w),y=ml(y),D=ml(D*p.denominator(D)),den=int(p.denominator(D))))
if __name__=='__main__':initial()
