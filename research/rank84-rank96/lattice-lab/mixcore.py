from mix17 import data
from q17 import *
@lru_cache(4)
def structure(typ='P'):
    G,S,T=data(typ);f=read(IN/f'mixend{typ}.json')
    Q=list(map(mat,f['basis']))
    B=mat(f['E'])
    units=[sum(t*a for t,a in zip(c,Q))*s for s in [1,-1]for c in f['units']]
    assert len(units)==12
    J=next(x for x in units if x**2==-1)
    w=next(x for x in units if x**2+x+1==0)
    assert J*w==w**2*J
    if typ=='P':
        Q=[e(32),w,J,w*J]
        B=diag(mat([[2,-1],[-1,2]]),2)
    else:
        U=p.Mat([vect(G*Y-tr(Y)*G) for Y in Q])
        V=p.matkerint(U)
        for c in V:
            A=sum(t*a for t,a in zip(c,Q) if t)
            R=2*A-p.trace(A)/16
            if R**2==17:break
        assert R**2==17 and R*T==T*R and R*S==S*R and Z((1+R)/2)
        assert tr(G*R)==G*R
        for sign in [-1,1]:
            Y=G*(17+sign*4*R)/17
            if Z(Y) and det(Y)==1:
                assert is_even(Y)
                if sign==-1: R=-R
                G=Y
                break
        else:raise ArithmeticError('twist')
    X=p.Mat([vect(a)for a in Q])
    idx=[int(i)-1 for i in p.matindexrank(X)[0]]
    def sample(X):return p.Mat([col([w[i]for i in idx]) for w in X])
    A=sample(X)**-1
    def coords(R):
        Y=p.Mat([vect(a)for a in R]);C=A*sample(Y)
        assert X*C==Y and Z(C)
        return C
    rights=[coords([x*a for x in Q])for a in Q]
    assert det(B)==(9 if typ=='P' else 17**4)
    return G,S,T,Q,B,rights
def init(typ='P',n=3):
    _,_,_,Q,B,R=structure(typ)
    return diag(B,n),[diag(x,n)for x in R],e(n*len(Q))
def tensor(P,typ='P'):
    G,S,T,O,B,R=structure(typ);d=len(O);m=len(P)//d
    den=int(p.denominator(P));N=P*den
    def assemble(v):
        return tr(p.matconcat([tr(sum(y*z for y,z in zip(v[i*d:(i+1)*d],O)))for i in range(m)]))
    A=p.matconcat([assemble(v)for v in N])
    H=p.mathnf(A,4)[0]/den
    J=gram(H,diag(G,m))
    X=p.qflllgram(J,1)
    H*=X
    U=H**-1
    ops=[U*diag(t,m)*H for t in [S,T]]
    assert Z(U*A/den) and all(Z(t)for t in ops)
    G=gram(X,J)
    assert is_even(G)
    return G,H,ops
def fixed(G,S,T):
    b=S*T
    if b**3==-1:b=-b
    assert b**3==1
    V=p.matkerint(b-1)
    K=gram(V,G)
    V*=p.qflllgram(K,1)
    return gram(V,G),V
def compute(typ='P'):
    G,S,T,Q,B,R=structure(typ)
    H,K=fixed(G,S,T)
    say(typ,'main',det(G),'fixed',p.factor(det(H)),mv(H))
    if typ=='P':
        G=17*G**-1
        U=p.qflllgram(G,1);G=gram(U,G)
        say('Pdual',G[0,0],p.qfminim(G,68,1)[:2])
if __name__=='__main__':
    compute('Q');compute('P')
