from base import *
from eta84 import *
from fractions import Fraction as Q
def expand(N,k,a,s,t=26,orders=(8,8,2,2)):
    d=dim(N,k,s)
    b=eta_basis(N,k,a,s)
    x={}
    for r,o in sorted(b,key=lambda z:sum(abs(y) for y in z[0])):x.setdefault(o[0],r)
    B=list(x.values())
    if len(B)<d:
        vec=p.Mat([col(eta(N,r,d+1)) for r in B])
        assert p.matrank(vec)==len(B)
        for r,o in b:
            if r in B:continue
            V=col(eta(N,r,d+1))
            if p.matrank(p.matconcat([vec,V]))==len(B):continue
            B.append(r);vec=p.matconcat([vec,V])
            if len(B)==d:break
    assert len(B)==d,(N,k,len(B),d)
    V=p.Mat([col(eta(N,r,d+1)) for r in B])
    assert p.matrank(V)==d
    X=[theta_imgs(N,k,a,s,r,t) for r in B]
    lock=[(l,j) for l,c in enumerate(orders) for j in range(c)]
    free=[(l,j) for j in range(1,t) for l in [2,3,0,1] if j>=orders[l]]
    seq=lock+free
    Y=p.Mat([col([x[l][j] for x in X]) for l,j in seq])
    piv=[int(i)-1 for i in p.matindexrank(Y)[1]]
    assert len(piv)==d
    W=p.Mat([Y[j] for j in piv])**-1*Y
    cs=[i for i in piv if i<len(lock)]
    us=[i for i in piv if i>=len(lock)]
    for u,v in product([1,-1],repeat=2):
        signs=[1,u,v,(-1)**(k//2)]
        first=lambda i: signs[seq[i][0]] if seq[i][1]==0 else 0
        H=p.Mat([col([first(i) if i in cs else 0 for i in piv])]+[signs[seq[i][0]]*e(d)[j] for j,i in enumerate(piv) if i in us])
        Z0=tr(H)*W
        if any(Z0[0,i]!=first(i) for i in range(len(lock))):continue
        A=[[None]*t for j in range(4)]
        for j,(c,l) in enumerate(seq):A[c][l]=list(signs[c]*Z0[j])
        yield (u,v),[seq[i] for i in us],A
def report():
 for a,s in [(10,12),(10,14),(6,16),(10,16)]:
    for z,l,M in expand(5,10,a,s):
        bad=[(i,j) for i,Q0 in enumerate(M) for j,v in enumerate(Q0) if v[0]<0]
        if not bad:say('GO',a,s,z,l,[x[0] for x in M[0][8:12]],[x[0] for x in M[1][8:12]],[x[0] for x in M[2][2:6]],[x[0] for x in M[3][2:6]])
 for k,a,s in [(24,24,12),(28,28,14),(32,32,16),(32,32,12),(32,32,14)]:
    say('TEST',k,a,s)
    for z,l,M in expand(5,k,a,s,t=36,orders=(8,8,16,16)):
        bad=[(i,j) for i,Q0 in enumerate(M) for j,v in enumerate(Q0) if v[0]<0 and max(v)<=0]
        say('  ',z,len(l),'FAIL' if bad else 'GO',bad[:4],M[0][8][0])
if __name__=='__main__':report()
