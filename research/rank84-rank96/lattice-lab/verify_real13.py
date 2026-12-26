"""Explicit split order-13 extensions. All vectors are tested in ambient coordinates."""
from base import *
from itertools import product,combinations
from collections import Counter
P=13
squares={i*i%P for i in range(1,P)}
def blocks(S):
    out=[]
    for k in range(7):
        nums=Counter(sum(x)%13 for x in combinations(sorted(squares),k))
        assert all(nums[j]==nums[1 if j in squares else 2] for j in range(1,13))
        out.append((-1)**k*(nums[0]*e(16)+nums[1]*(S-1)/2+nums[2]*(-S-1)/2))
    return out[::-1]
def model(G,S):
    Co=blocks(S)
    def rel(j):return 6*e(16) if j==0 else (S-1)/2 if j%13 in squares else (-S-1)/2
    g=p.matconcat([tr(p.matconcat([G*rel(j-i) for i in range(6)])) for j in range(6)])
    W=[p.Mat([e(96)[16*i+j] for j in range(16)]) for i in range(6)]
    Zett=p.matconcat(W[1:]+[-sum(w*v for w,v in zip(W,Co))])
    assert Z(Zett) and Zett**13==e(96)
    for i in range(6,13):W.append(Zett*W[-1])
    tau=p.matconcat([W[(j*4)%13] for j in range(6)])
    assert Z(tau) and gram(tau,g)==gram(Zett,g)==g and tau**6==e(96)
    assert tau*Zett==Zett**4*tau and det(g)==13**40
    return g,tau,Zett
def hyperbolic(H):
    d=len(H)
    if d==0:return p.matrix(0,0)
    h=p.Mod(H,P)
    for k in range(1,d+1):
        a=next((col([1]+list(u)+[0]*(d-k)) for u in product(range(P),repeat=k-1) if q(col([1]+list(u)+[0]*(d-k)),h)==0),None)
        if a is not None:break
    assert a is not None
    c=h*a;t=next(i for i,z in enumerate(c) if z!=0)
    b=e(d)[t]/c[t];b-=a*(q(b,h)/2)
    if d==2:return p.Mat([a,b])
    X=p.matker(tr(p.Mat([h*a,h*b])))
    K=X*hyperbolic(gram(X,h))
    return p.Mat([a]+list(K[:d//2-1])+[b]+list(K[d//2-1:]))
def quotient(G,S):
    W=p.Mod(G*S,13)
    piv=[int(i)-1 for i in p.matindexrank(W)[1]]
    B=p.Mat([e(16)[k] for k in piv]);B*=hyperbolic(gram(B,W))
    H=gram(B,W);R=H*tr(B)*W
    assert R*B==e(8) and R*S==0 and tr(R)*H*R==W
    return p.lift(R),p.lift(H)
def main():
    assert __debug__
    p.allocatemem(600000000,silent=True)
    hist=Counter();f=read(IN/'real13cases.json')
    assert len(f)==11
    for i,d in f.items():
        G=mat(d['G']);S=mat(d['S'])
        assert det(G)==1 and p.qfsign(G)==[16,0] and G==tr(G)
        assert S*S==13 and Z((S+1)/2) and tr(G*S)==G*S
        assert p.qfminim(G,1,1)[0]==0
        R,H=quotient(G,S);g,t,z=model(G,S)
        m=p.Mod(H,13)
        A=[p.Mod(p.matconcat([R*pow(k,j,13) for k in range(6)]),13) for j in range(6)]
        assert is_even(g) and p.qfsign(g)==[96,0]
        assert len(d['flags'])==64
        flags=set()
        for k,(u,r,l,(typ,n,x)) in enumerate(d['flags']):
            U=p.Mod(mat(u),13)
            assert 0<=l<=r<=4 and p.matrank(U)==4 and gram(U,m)==0
            def subset(h):
                if h==0:return e(8)
                return tr(p.matker(tr(p.Mat(list(U[:h])))))
            x=col(x)
            assert q(x,g)==13*n and 0<n<10
            assert t**(6//typ)*x==x
            hist[typ,n]+=1
            checks=[A[0]]
            marks=[]
            for h,j in [(l,1),(r,2),(4,3)]:
                K=subset(h)
                checks.append(K*A[j])
                if j!=3 and h:checks.append(tr(p.Mat(list(U[:h])))*m*A[6-j])
                marks.append(str(p.lift(tr(p.matimage(tr(K))))))
            flags.add(tuple(marks))
            assert all(Y*x==0 for Y in checks)
            if k==0:
                w=d['sample'];B=mat(w['B']);M=mat(w['G'])
                assert gram(B,g)==13*M and is_even(M) and det(M)==1
                assert all(Y*B==0 for Y in checks)
                W=B**-1
                assert Z(W*t*B) and Z(W*z*B) and Z(W*x)
                assert w['i']==int(i) and q(col(w['x']),M)>0
        assert len(flags)==64
    assert hist=={(3,6):406,(2,4):63,(2,6):29,(2,8):206}
    say('Split 13:6 checked',len(f),'sample Gram matrices,',sum(hist.values()),'flag witnesses',hist)
if __name__=='__main__':main()
