"""The C4 and C8 fixed lattices for rank 96 with C17:C16 action."""
from proofs.frames17 import reps
from craig import *
from etype.core import _kron
def coords(C):
    if C.ncols()==0:return C
    return p.Mat([C[int(u)-1] for u in p.matindexrank(p.Mod(C,17))[1]])
def planes(A):
    U=coords(mat(A))
    assert len(U)==3 and p.Mod(tr(U)*U,17)==0
    for k in range(4):
        if k==0:yield [],p.matrix(6,0)
        elif k==3:yield [0,0,0],U
        else:
            for i in range(3):
                for v in product(range(17),repeat=2-i):
                    h=[0]*i+[1]+list(v)
                    y=p.Mat(col(h)) if k==1 else p.lift(p.matker(p.Mod(p.Mat(h),17)))
                    yield [k]+h,p.lift(p.Mod(U*y,17))
def ort(A):
    if len(A)==0:return e(6)
    return p.lift(p.matker(p.Mod(tr(A),17)))
def rows(A):return ml(A) if len(A) else [[] for _ in range(6)]
def scale_moment(Cs,m,neg=False,k=6,r=17):
    gen=3 if r==17 else int(p.znprimroot(r))
    ell=(r-1)//m
    assert len(Cs)==ell
    # In the fixed case the final coefficient is unconstrained.
    # Sign case retains moments m/2, 3m/2, ... .
    ts=[m*(i+1)-(m//2 if neg else 0) for i in range(ell)]
    B=concat([_kron(p.Mat(col([pow(gen,-j*t,r) for j in range(ell)])),C) for t,C in zip(ts,Cs) if len(C)>0])
    X=p.mathnf(concat([p.lift(p.Mod(B,r)),r*e(k*ell)]),4)[0]
    H=e(ell)+(0 if neg else m)*p.matrix(ell,ell,[1]*(ell*ell))
    Z=gram(X,_kron(H,e(k)))/r
    assert det(Z)==1 and p.denominator(Z)==1
    V=p.qflllgram(Z,1)
    return X*V,gram(V,Z)
def test4():
    cnt=Counter();Z=[]
    for j,(a,m) in enumerate(reps()):
        A=mat(list(map(list,a)));C=coords(tr(A))
        # The columns of tr(A) are the normalized ortho-frame rows.
        for sig,K in planes(list(map(list,zip(*a)))):
            W,Q=scale_moment([K,C,ort(K),e(6)],4)
            good=p.qfminim(Q,2,1)
            if good[0]:
                v=W*good[2][0];nr=int(q(good[2][0],Q))
                assert 0<nr<3
                colv=list(map(int,v))
            else:nr=3;colv=[]
            cnt[j,len(K),nr]+=1
            Z.append(dict(rep=j,sig=sig,A=rows(K),v=colv,n=nr))
    mkout(PR/'C4-17.json',Z)
    say(len(Z),sorted(cnt.items()))
if __name__=='__main__':test4()
def plus(A,B):
    if not len(A):return B
    if not len(B):return A
    return coords(concat([A,B]))
def span(A,D):
    if len(D)==0:return True
    return len(plus(A,D))==len(A)
def within(A,B,U):
    d=len(B)-len(A)
    assert 0<=d<=2
    yield A
    if d==0:return
    if d==2:
        L=plus(A,B)
        x,y=L[len(A)],L[len(A)+1]
        assert span(L,A) and span(plus(p.Mat(x),p.Mat(y)),p.Mat(x)) and len(plus(A,plus(p.Mat(x),p.Mat(y))))==len(B)
        for h in list(range(17))+[None]:
            w=x+h*y if h is not None else y
            yield plus(A,p.lift(p.Mod(p.Mat(w),17)))
    yield B
def wmat(x):return mat(x) if x[0] else p.matrix(6,0)
def check4minus():
    cases=read(PR/'C4-17.json')
    stats=Counter();result=[]
    for j,z in enumerate(cases):
        if z['v']:continue
        a=reps()[z['rep']][0]
        U=coords(mat(list(map(list,zip(*a)))))
        A=wmat(z['A']);O=p.matrix(6,0)
        for B in within(O,A,U):
            for D in within(A,U,U):
                W,G=scale_moment([B,D,ort(D),ort(B)],4,True)
                chk=p.qfminim(G,2,1)
                qv=list(map(int,W*chk[2][0])) if chk[0] else []
                stats[z['rep'],len(A),not qv]+=1
                result.append(dict(idx=j,B=rows(B),D=rows(D),v=qv))
        if j%20==0:say('step',j,len(result))
    say('done',len(result),stats)
    mkout(PR/'C4minus-17.json',result)
