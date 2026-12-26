"""Isolate one real rational cuspidal constituent in the torus permutation action."""
from sl17 import *
def build_psl3(sign=1):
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
    weights={1:16,2:16,3:-2,6:-2,9:1,18:1,17:-1,34:-1}
    A=matop([(x,weights[o[x]]) for x in L if o[x] in weights])
    assert A==tr(A) and A*A==306*A and p.trace(A)==16*306
    W=p.mathnf(A,4)[0];assert len(W)==16
    W*=p.qflllgram(tr(W)*W,1)
    X=(tr(W)*W)**-1*tr(W)
    S,T=[X*matop([(h,1)])*W for h in [(0,1,16,0),(1,1,0,1)]]
    G=tr(W)*W;G/=p.content(G)
    assert S**2==e(16) and T**17==e(16) and all(Z(h) and gram(h,G)==G for h in [S,T])
    for a in range(1):
        print(sign,p.factor(p.matdet(G)),Counter(map(int,p.matsnf(G))),is_even(G),min(int(G[i,i]) for i in range(16)))
    mkout(IN/f'psl17q-{sign}.json',dict(G=ml(G),S=ml(S),T=ml(T)))
    return [[q,[ml(S),ml(T)],q] for q in [2,3,17]]
if __name__=='__main__':
    out=build_psl3()+build_psl3(-1)
    (IN/'psl17q_gens.g').write_text('DATA:='+json.dumps(out)+';;\n')
