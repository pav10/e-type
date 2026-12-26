"""Isolate one real rational cuspidal constituent in the torus permutation action."""
from sl17 import *
def build_psl(sign=1):
    L=list(group());o={x:order(x) for x in L}
    r=next(x for x in L if o[x]==18)
    r1=next(x for x in L if mul(r,x)==mul(x,power(r,17)))
    D=[power(r,i) for i in range(18)];N=D+[mul(r1,t) for t in D]
    assert len(set(N))==36
    Y=[];ix={}
    for y in L:
        if y in ix:continue
        Y.append(y)
        for i,x in enumerate(N):ix[mul(x,y)]=len(Y)*(1 if i<18 else sign)
    n=len(Y);assert n==136
    def matop(weights):
        U=np.zeros((n,n),np.int64)
        for j,y in enumerate(Y):
            for x,w in weights:
                k=ix[mul(y,x)]
                U[abs(k)-1,j]+=(w if k>0 else -w)
        return mat(U.tolist())
    weights={1:16,2:16,3:1,6:1,17:-1,34:-1}
    A=matop([(x,weights[o[x]]) for x in L if o[x] in weights])
    assert A==tr(A) and A*A==102*A and p.trace(A)==48*102
    W=p.mathnf(A,4)[0];assert len(W)==48
    W*=p.qflllgram(tr(W)*W,1)
    X=(tr(W)*W)**-1*tr(W)
    S,T=[X*matop([(h,1)])*W for h in [(0,1,16,0),(1,1,0,1)]]
    t=(D[2][0]+D[2][3])%P
    R=X*matop([(x,1) for x in L if (x[0]+x[3])%P==t])*W/(-17)
    assert R**3-3*R+1==0 and R*S==S*R and R*T==T*R
    Z0=p.matconcat([e(48),R,R**2]);d=p.denominator(Z0)
    M=p.mathnf(Z0*d,4)[0]/d
    W*=M;Z1=p.qflllgram(tr(W)*W,1);M*=Z1;W*=Z1
    G=tr(W)*W
    H=tr(p.Mat(list(W)))
    S,T,R=[M**-1*h*M for h in [S,T,R]]
    assert S**2==e(48) and T**17==e(48) and all(Z(g) and gram(g,G)==G for g in [T,S])
    assert Z(R) and tr(R)*G==G*R
    G/=p.content(p.matconcat([G,G*R,G*R**2]))
    for a in range(-3,6):
        B=G*(2-R)**a
        if Z(B):
            print(sign,a,p.factor(p.matdet(B)),Counter(map(int,p.matsnf(B))),is_even(B),min(int(B[i,i]) for i in range(48)))
    mkout(IN/f'psl17-{sign}.json',dict(G=ml(G),S=ml(S),T=ml(T),rho=ml(R)))
if __name__=='__main__':build_psl();build_psl(-1)
