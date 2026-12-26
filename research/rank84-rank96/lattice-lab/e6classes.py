from e6 import *
from craig import block2
import numpy as np
def get_y(a):
    # b = Pi*y modulo a. The remaining condition is 3+y*bar(y) in a O_F.
    M=op(a*2)
    E=P**-1*M
    assert Z(E)
    L=p.mathnf(E,4)[0]
    diag=[int(L[i,i]) for i in range(6)]
    numb=math.prod(diag)
    if numb>100000000:raise ArithmeticError
    A=realop(a);d=det(A)
    U=np.array(ml(d*A**-1),np.int64)
    assert np.max(abs(U))<10**9
    T=np.array([[tab[i][(j+3)%6][:3] for j in range(6)] for i in range(6)],np.int64)
    j1,j2=next(root for root in [(r,43-r) for r in range(43) if (3+49*r*r)%43==0])
    for v in range(0,numb,1<<18):
        y=np.arange(v,min(v+(1<<18),numb),dtype=np.int64)
        R=[]
        for h in diag:R.append(y%h);y=y//h
        C=np.stack(R,axis=1);s=C.sum(axis=1)%43
        C=C[(s==j1)|(s==j2)]
        t=(C[:,None,:]@T.reshape(6,18)).reshape(-1,6,3)
        W=(C[:,None,:]@t).reshape(-1,3)-3
        chk=((W%d)@(U.T%d))%d
        for j in np.flatnonzero(np.all(chk==0,axis=1)):
            b=P*col(C[j].tolist())
            b=list(map(int,b))
            B=op(b)
            V=op(star(b))
            cc=M**-1*(3*op(RHO)+B*V)
            assert Z(cc) and Z(P**-1*cc)
            c=elm(cc)
            assert c==star(c)
            yield b,c
def objects(a):
    iA=gram6(a*2)
    J0=op([1,0,0,0,0,0])
    g=dsum(J0,J0)
    for b,c in get_y(a):
        t=gram6(b)
        G=block2(iA,t,tr(t),gram6(c))
        assert is_even(G) and det(G)==729 and Z(3*G**-1)
        L=p.qflllgram(G,1);H=gram(L,G)
        if min(int(H[i,i]) for i in range(12))<=2 or int(p.qfminim(H,2,1)[0]):yield None;continue
        yield H,L**-1*g*L,b,c
def go(start=0,end=100):
    axes=read(IN/'e6-axes.json')
    t0=time.monotonic()
    for i,a in enumerate(axes):
        if not start<=i<end:continue
        path=IN/f'e6c-{i}.json'
        if path.exists():continue
        result=[];count=0;red=0
        for obj in objects(a):
            count+=1
            if not obj:continue
            H,J,b,c=obj;red+=1
            result.append(dict(a=a,b=b,c=c,H=ml(H),J=ml(J)))
        say(i,det(realop(a))//43,count,red,round(time.monotonic()-t0,2))
        mkout(path,result)
if __name__=='__main__':go(*map(int,sys.argv[1:]))
