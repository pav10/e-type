from mix13 import data
from q17 import *
@lru_cache(1)
def model():
    G,S,T=data('Q')
    f=read(IN/'S13endQ.json')
    O=list(map(mat,f['basis']));B=mat(f['E'])
    assert det(B)==13**4
    Sym=p.Mat([vect(G*A-tr(A)*G)for A in O])
    K=p.matkerint(Sym)
    for v in K:
        h=sum(x*y for x,y in zip(v,O))
        J=2*h-p.trace(h)/12
        if J*J==13:break
    assert J*J==13 and Z((J+1)/2)
    for sign in [1,-1]:
        Y=G*(13+sign*3*J)/26
        if is_even(Y) and det(Y)==1:
            J*=sign;G=Y;break
    else:raise ArithmeticError('twist')
    A=p.Mat([vect(a)for a in O])
    ids=[int(x)-1 for x in p.matindexrank(A)[0]]
    def sample(M):return p.Mat([col([v[i]for i in ids])for v in M])
    U=sample(A)**-1
    def coords(E):
        Z0=p.Mat([vect(x)for x in E])
        D=U*sample(Z0)
        assert Z(D)and A*D==Z0
        return D
    R=[coords([x*y for x in O])for y in O]
    L=[coords([y*x for x in O])for y in O]
    C=coords([x*J for x in O])
    B1=B*(13+3*C)/26
    assert is_even(B1)and det(B1)==1
    return G,S,T,O,B,R,L,B1,C
@lru_cache(1)
def fixblock():
    G,S,T,O,B,R,L,B1,C=model()
    X=(S*T)**2
    assert X**3==1
    A=p.matkerint(X-1)
    A*=p.qflllgram(gram(A,G),1)
    K=gram(A,G)/3
    assert is_even(K) and det(K)==1
    for v in p.qfminim(K,4,3000)[2]:
        W=p.Mat([Y*A*v for Y in O])
        H=gram(W,G)/3
        if det(H)==1:return H,A*v
    raise ArithmeticError
def initial(n=4):
    G,S,T,O,B,R,L,B1,C=model()
    return diag(B,n),[diag(r,n)for r in R],e(8*n)
if __name__=='__main__':
    G,S,T,O,B,R,L,B1,C=model()
    say('Q13 Leech',p.qfminim(G,None,1)[:2])
    H,v=fixblock();say('fixed orbit norm',q(v,G),'H',H==B1,H==B-B1,'v',v)
    say('F3 split center',C)
