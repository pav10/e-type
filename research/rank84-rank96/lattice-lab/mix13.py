from base import *
from itertools import product
import numpy as np
from collections import Counter
P=13
I=(1,0,0,1)
def mul(g,h):
    a,b,c,d=g; x,y,z,w=h
    return ((a*x+b*z)%P,(a*y+b*w)%P,(c*x+d*z)%P,(c*y+d*w)%P)
def power(g,n):return I if n==0 else mul(g,power(g,n-1))
def order(g):
    z=I
    for j in range(1,35):
        z=mul(z,g)
        if z==I:return j
    raise ArithmeticError
def group():
    for a,b,c in product(range(P),repeat=3):
        if a:yield (a,b,c,((1+b*c)*pow(a,-1,P))%P)
        elif (b*c+1)%P==0:
            for d in range(P):yield a,b,c,d

def models(typ):
    L=list(group());orders={x:order(x)for x in L}
    split=typ=='P'
    d=14 if split else 6
    u=12 if split else 6
    rank=72 if split else 24
    r=next(x for x in L if orders[x]==d)
    D=[power(r,i) for i in range(d)]
    reps=[];idx={}
    for x in L:
        if x in idx:continue
        reps.append(x)
        for i,y in enumerate(D):idx[mul(y,x)]=(-1)**i*len(reps)
    n=len(reps);assert n==2184//d
    weight=({1:36,2:-36,7:1,14:-1,13:-3,26:3} if split else {1:12,2:-12,7:-2,14:2,13:-1,26:1})
    a0=[0]*n
    for x in L:
        j=idx[x]
        a0[abs(j)-1]+=weight.get(orders[x],0)*(1 if j>0 else -1)
    assert reps[0]!=I
    def act(x):
        ii=np.array([idx[mul(y,x)]for y in reps])
        m=np.empty_like(ii)
        m[np.abs(ii)-1]=np.sign(ii)*(np.arange(n)+1)
        return np.abs(m)-1,np.sign(m)
    ops=[(0,1,12,0),(1,1,0,1)]
    T=[act(x) for x in ops]
    A=np.zeros((n,n),np.int64)
    i0=idx[I]
    A[:,abs(i0)-1]=np.sign(i0)*np.array(a0)
    todo=[abs(i0)-1]
    B=[np.argsort(z[0])for z in T]
    for i in todo:
        for (v,s),perm in zip(T,B):
            j=perm[i]
            col0=A[v,i]*s*s[j]
            if not A[j,j]:
                A[:,j]=col0;todo.append(j)
            else:assert np.array_equal(A[:,j],col0)
    assert len(todo)==n and np.array_equal(A,A.T)
    c=2184//u
    assert int(A.trace())==rank*c
    A0=mat(A.tolist())
    rows=[int(i)-1 for i in p.matindexrank(A0)[0]]
    assert len(rows)==rank
    C=p.Mat([A0[i] for i in rows])
    def sub(H):return tr(p.Mat([tr(H)[i] for i in rows]))
    M=sub(C)
    Z0=M**-1*tr(C)
    assert C*Z0==A0 and A0*C==c*C
    d=int(p.denominator(Z0));H=p.mathnf(d*Z0,4)[0]/d
    Y=C*H
    assert Z(Y)
    G=tr(Y)*Y
    X=p.qflllgram(G,1)
    Y*=X;G=gram(X,G)/p.content(G)
    Y0=np.array(Y.python(),np.int64)
    S=[]
    for v,s in T:
        Q=mat((Y0[v,:]*s[:,None]).tolist())
        h=sub(Y)**-1*sub(Q)
        assert Y*h==Q and Z(h) and gram(h,G)==G
        S.append(h)
    assert S[0]**2==-1 and S[1]**13==1
    say(typ,'proj',c,'gram',Counter(map(int,p.matsnf(G))),'min',min(G[j,j]for j in range(rank)))
    mkout(IN/f'S13{typ}.json',dict(G=ml(G),S=ml(S[0]),T=ml(S[1])))
    return [ml(A)for A in S]
def data(typ):
    f=read(IN/f'S13{typ}.json')
    return [mat(f[k])for k in ('G','S','T')]
def export():
    D=[]
    for typ in ('P','Q'):
        S=models(typ)
        for ell in [2,3,7,13]:D.append([typ,S,ell])
    (IN/'S13.g').write_text('DATA:='+json.dumps(D)+';;\n')
if __name__=='__main__':export()
