"""Fixed sublattices and moments of the 17:8 descent."""
from flags17 import *
def prep(i,b,s):
    f=read(IN/'real17.json');M=mat(f['G']);S=mat(f['S'][i])
    R,H=quotient(M,S)
    g,t=model(S)
    V=p.matkerint(t**(8//b)-s)
    assert len(V)==96//b
    B=gram(V,g)/b
    assert Z(B)
    t0=p.qflllgram(B,1)
    B=gram(t0,B);V*=t0
    A={}
    for j in range(8):
        P=p.matconcat([R*pow(k,j,17) for k in range(8)])
        X=p.lift(p.Mod(P*V,17))
        if X==0:continue
        A[j]=X
        assert j%b==(0 if s==1 else b//2)
    T=p.Mod(p.matconcat([tr(X) for X in A.values()]),17)
    assert p.matrank(T)==len(A)*6
    return V,B,A,H
def build(fold,U,W=None):
    V,G,A,H=fold
    spaces={0:e(6),4:H*U}
    if W is not None:
        spaces[6]=H*W
        spaces[2]=p.lift(p.matker(p.Mod(tr(W),17))) if len(W) else e(6)
    P=tr(p.matconcat([tr(A[j])*spaces[j] for j in A if len(spaces[j])]))
    K=p.lift(p.matker(p.Mod(P,17)))
    X=p.mathnf(p.matconcat([K,17*e(len(G))]),4)[0]
    H0=gram(X,G)/17
    assert Z(H0) and det(H0)==1
    T=p.qflllgram(H0,1)
    return X*T,gram(T,H0)
def test(fold,U,W,b,block=0):
    A,G=build(fold,U,W)
    lim=9//b
    i=min(range(len(G)),key=lambda i:G[i,i])
    if G[i,i]<=lim:y=e(len(G))[i]
    elif block:
        m,w=bkz_shortest(G,block=block,target=lim,input_coords=True)
        if m>lim:return None
        y=col(w)
    else:
        r,_,x=p.qfminim(G,lim,1)
        if not r:return None
        y=x[0]
    v=fold[0]*A*y
    k=q(y,G)
    assert 0<k<=lim
    return [int(k)*b,list(map(int,v))]
def go():
    path=PR/'real17';path.mkdir(exist_ok=True)
    t0=time.time()
    for i in range(10):
        file=path/f'four-{i}.json'
        if file.exists():continue
        U,ids,gs=read(IN/f'real17flags-{i}.json')
        fold=prep(i,4,1)
        rows=[test(fold,mat(u),None,4) for u in U]
        say(i,len(U),Counter(w[0] if w else 'open' for w in rows),round(time.time()-t0,1))
        mkout(file,rows)
if __name__=='__main__':go()
