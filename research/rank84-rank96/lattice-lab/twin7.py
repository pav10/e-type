from verification_base import *
from collections import Counter
from itertools import product
import numpy as np
def arr(X):return np.array(X.python(),np.int64)
f=read(IN/'seven84codes.json')
G,a,D,b,Q,t,U=[mat(f[k])for k in ['G','a','D','b','Q','t','U']]
N={int(k):list(map(mat,v)) for k,v in read(IN/'ct_normalizer.json').items()}
def leading(Y):return arr(p.lift(p.Mod(Q,7)**-1*Y*Q))[:2,:2]
def classify():
    for i in [1,6]:
        for h in [0,1]:
            seen=set();out=[]
            for X in N[i]:
                T=D**h*X
                if T**16!=3**(8*h)*e(12):continue
                if str(T) in seen:continue
                orb={str(Y*T*Y**-1)for Y in N[1]};seen|=orb
                A=T*T/(3**h)
                v=leading(T);s='-' if T*T==-3**h else '+' if T*T==3**h else '?'
                out.append((len(orb),s,int(p.trace(T)),int(p.trace(A)),v.tolist()))
            say(i,h,len(seen),out)
if __name__=='__main__':classify()
def adic_E():
    z=(D-1)/2
    T=next(D*x for x in N[6] if (D*x)**2==-3 and np.array_equal(leading(D*x),2*np.eye(2)))
    say('T',T*b==b*T,T*D==D*T,'b',leading(b))
    A=p.Mod(leadingm(b),7)
    M=p.Mod(Q,7)
    X=p.Mat(list(M[:2]))
    X=(X+T*X/2)/2
    X=(X+b*X*A**-1)/2
    X=(X+D*X*leadingm(D)**-1)/2
    J=p.Mod(mat([[0,1],[-1,0]]),7)
    for k in range(1,6):
        B=tr(X)*G*t**(5-k)*X
        X=X+t**k*X*(J*B/2)
    Y=p.matconcat([t**k*X for k in range(6)])
    assert gram(Y,G)==gram(M,G)
    assert X*A==b*X and X*leadingm(D)==D*X and T*X==2*X
    return T,p.lift(Y)
def leadingm(A):return mat(leading(A).tolist())
def sl():
    return [mat([[a,b],[c,d]]) for a,b,c,d in product(range(7),repeat=4) if (a*d-b*c)%7==1]
def colors():
    T,Y=adic_E()
    z=(D-1)/2
    H=[leadingm(b**i*z**j)for i in range(4)for j in range(3)]
    B=mat([[0,-1],[1,0]])
    L=sl()
    def coset(g):
        return sorted(str(p.lift(p.Mod(h*g,7)))for h in H)[0]
    out={};cols={}
    for g in L:
        U=p.lift(p.Mod(g*B*g**-1,7))
        cols.setdefault(coset(g),g)
        if U in H:out.setdefault(coset(g),g)
    say('counts',len(out),len(cols),'solutions',list(out.values()))
    assert len(out)==4 and len(cols)==28
    out=list(out.values())
    return T,Y,out,list(cols.values())
def writeB():
    import gzip
    R=np.loadtxt(gzip.open(IN/'short7.txt.gz'),np.int64)
    X=R[:,9:]
    T,Y,C,H=colors()
    M=arr(p.lift(p.Mod(Y,7)**-1))
    K=X@M.T%7
    assert not np.any(K[:,:4])
    def coord(g):
        return (K[:,4:].reshape(-1,2)@arr(p.lift(p.Mod(g,7)**-1)).T%7).reshape(-1,8)
    A=np.column_stack([R[:,0]]+[coord(g)for g in C])
    np.savetxt(OUT/'B4short.txt',A,fmt='%d')
    mkout(IN/'B4data.json',dict(Y=ml(Y),T=ml(T),C=list(map(ml,C)),colors=list(map(ml,H))))
if __name__=='__main__':writeB()
