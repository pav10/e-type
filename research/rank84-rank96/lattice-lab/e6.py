"""Gaussian periods in the sextic subfield of the field of 43rd roots."""
from base import *
from itertools import product
from collections import Counter
Q=43
N=6
cosets=[sorted({pow(3,i+N*k,Q) for k in range(7)}) for i in range(N)]
pos={k:i for i,c in enumerate(cosets) for k in c}
def mult(i,j):
    arr=Counter((u+v)%Q for u in cosets[i] for v in cosets[j])
    return [arr[c[0]]-arr[0] for c in cosets]
tab=[[mult(i,j) for j in range(N)] for i in range(N)]
def op(a):return mat([[sum(x*tab[i][j][k] for i,x in enumerate(a)) for j in range(N)] for k in range(N)])
def elm(w):return list(map(int,-w*col([1]*6)))
def star(a):return list(a[3:])+list(a[:3])
def realop(a):
    A=op(list(a)*2)
    return p.Mat([col((A[i]+A[i+3])[:3]) for i in range(3)])
def positive(Tr):
    from math import isqrt
    L=isqrt(15*Tr**2//43)+1
    for x in range(-L,L+1):
        for y in range(-L,L+1):
            z=-x-y-Tr
            sq=43*(x*x+y*y+z*z)-14*Tr*Tr
            if sq>=Tr*Tr:continue
            a=[x,y,z];W=realop(a)
            assert p.trace(W)==Tr and p.trace(W**2)==sq
            n=det(W)
            if n>0:
                assert n%43==0
                yield a,n//43,W
def raw():
    for t in [43,86]:
        a=list(positive(t))
        say(t,len(a),Counter(n for _,n,_ in a))
        ideals={str(p.mathnf(W)):(x,n) for x,n,W in a}
        say('ideals',len(ideals),Counter(n for _,n in ideals.values()))
    say('minrho',[(x,n) for x,n,_ in positive(43) if n==1][:3])
if __name__=='__main__':raw()
PI=[-3,1,1,3,-1,-1]
P=op(PI)
RHO=elm(P*op(star(PI)))
assert RHO==[-203,-123,-147]*2
U=realop([1,0,0]);f=p.charpoly(U);NF=p.bnfinit(f,1);z=p.Mod(p('x'),f)
eta=p.Mat([-(U**i)*col([1]*3) for i in range(3)])
def toF(x):
    a,b,c=eta**-1*col(x)
    return a+b*z+c*z**2
def fromF(w):
    y=eta*col(list(p.Vecrev(p.lift(w),3)))
    assert Z(y)
    return list(map(int,y))
def ftpos(a):
    return p.trace(a)>0 and p.trace(a)**2>p.trace(a*a) and p.norm(a)>0
def makepos(a):
    u,v=NF.bnf_get_fu()
    for s in [1,u,v,u*v]:
        y=s*a
        if p.norm(y)<0:y=-y
        if ftpos(y):break
    else:raise ArithmeticError
    while True:
        t=next((u**i*v**j for i,j in product((-2,0,2),repeat=2) if p.trace(y*u**i*v**j)<p.trace(y)),None)
        if t is None:break
        y*=t
    return y
def ikey(a):
    return min(str(p.mathnf(realop(a[i:]+a[:i]))) for i in range(3))
def divisors_ideal(a,norm_only=False):
    fac=p.idealfactor(NF,toF(a))
    A,B=fac[0],fac[1]
    for tup in product(*(range(int(t)+1) for t in B)):
        if norm_only and any((int(u)-t)%2 and int(h[0])!=43 and int(p.znorder(p.Mod(int(h[0]),43)))%2==0 for h,u,t in zip(A,B,tup)):
            continue
        J=p.matid(3)
        for h,u in zip(A,tup):
            if u:J=p.idealmul(NF,J,p.idealpow(NF,h,u))
        if int(p.idealnorm(NF,J))%43:continue
        t=p.bnfisprincipal(NF,J)[1]
        y=makepos(p.nfbasistoalg(NF,t))
        assert p.idealhnf(NF,y)==J and p.trace(y)%43==0 and ftpos(y)
        yield fromF(y)
def gram6(x):
    # Bilinear matrix of Tr(a*conj(u)*v)/43 in the sextic period basis.
    # trace of a nonidentity period is -1.
    return (43*e(6)-7*p.matrix(6,6,[1]*36))*op(x)/43
def primitive_as():
    axes={};seen=set()
    for a,n,wt in positive(86):
        if ikey(a) in seen:continue
        seen.add(ikey(a))
        for y in divisors_ideal(a):
            k=ikey(y)
            if k in axes:continue
            A=gram6(y*2)
            assert is_even(A) and Z(A)
            if mv(A)!=4:continue
            axes[k]=y
    out=sorted(axes.values(),key=lambda a:(det(realop(a)),a))
    say('axes',len(out),[(det(realop(a))//43,-sum(a)//43) for a in out])
    mkout(IN/'e6-axes.json',out)
    return out
