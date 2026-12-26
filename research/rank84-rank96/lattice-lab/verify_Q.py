"""Rank-three quaternionic lattices for Q, checked with explicit rational frames."""
from mixdata import *
import quaternion_frame as qf
def integral(P,G,R,B):
    X=[P**-1*A*P for A in R];K=gram(P,G)
    assert is_even(K) and all(Z(a)for a in X) and abs(p.matdet(P))==1
    for y in K:
        A=p.Mat([tr(a)*y for a in X])
        assert Z(A*B**-1)
    return K,X
def fixed_generator():
    G,S,T,O,B,R=structure('Q')
    v=col([1,-16,-5,-9,15,7,11,0,15,8,-1,7,-11,-9,11,-5,8,13,-3,-1,-1,3,0,3,-11,-8,0,-4,12,-4,4,-3])
    X=p.Mat([a*v for a in O])
    H=gram(X,G)/3
    assert is_even(H) and det(H)==1
    assert (S*T)**2*X==X
    return H,v
def member(P,w,d):
    G,S,T,O,B,R=structure('Q')
    assert Z(2*P) and Z(2*P**-1)
    V=2*P
    def image(v):
        return tr(p.matconcat([tr(sum(y*z for y,z in zip(v[i*8:i*8+8],O)))for i in range(3)]))
    M=p.matconcat([image(v)for v in V])
    # 2P contains 4 times the free module. Solve in this finite quotient.
    K=p.mathnfmodid(M,4)
    assert abs(det(K))==2**96
    assert Z(K**-1*(2*w/d)) and q(w,diag(G,3))==8*d*d
def verify(test=True):
    assert __debug__
    p.allocatemem(1300000000,silent=True)
    G,R,I=init('Q')
    B=structure('Q')[4];F,v=fixed_generator()
    L=read(IN/'Qframes.json')
    assert len(L)==22
    if test:wits=read(IN/'Qvectors.json')
    m=Fr();types=Counter();idx={}
    for i,d in enumerate(L):
        P=mat(d['P'])/d['den']
        K,X=integral(P,G,R,B)
        J=gram(P,diag(F,3));assert is_even(J) and det(J)==1
        n,r,W=p.qfminim(J,2,1)
        assert int(n)==d['fixedroots']
        key=(tuple(map(int,p.qfrep(K,6,1))),int(n))
        for a in idx.get(key,[]):assert next(qf.isoms(a,K,X,True),None) is None
        # Independently find the full isometry count.
        A,cache=qf.frame(K,X)
        assert int(d['order'])==sum(1 for _ in qf.isoms(A,K,X,T=cache))
        idx.setdefault(key,[]).append(A)
        m+=Fr(1,d['order'])
        if n:
            assert q(W[0],J)==2
            types[6]+=1
        elif test:
            a,b=wits[str(i)]
            member(P,col(a),b)
            types[8]+=1
        say('Q class',i,'order',d['order'],'roots',n)
    assert m==Fr(237431,362880)
    if test:assert types=={6:15,8:7}
    say('Mass',m,'witness norms',types)
if __name__=='__main__':verify()
