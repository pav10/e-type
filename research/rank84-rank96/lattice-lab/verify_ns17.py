"""Quaternion modules for the nonsplit normalizer. Verify the two auxiliary genera and the base tensors."""
from q17 import *
from q17fastN import kpair
import quaternion_frame as qf
from collections import defaultdict
def check_model():
    G,z,t,O,B,R,L=module()
    assert is_even(G) and det(G)==1 and p.qfsign(G)==[32,0]
    assert z**17==1 and det(z-1)!=0 and t**16==-1 and t*z==z**3*t
    assert gram(z,G)==gram(t,G)==G
    assert p.qfminim(G,3,1)[0]==0 and min(G[i,i]for i in range(32))==4
    assert p.matdet(B)==17**2
    for i,a in enumerate(O):
        for j,b in enumerate(O):
            assert 16*B[i,j]==p.trace(G**-1*tr(a)*G*b)
            assert a*b==sum(z*h for z,h in zip(R[j][i],O))
    say('Nonsplit order 17. Rank 32, determinant one, minimum four.')
def check_class(N=False):
    B,R,_=initial()
    D=module()[4]
    name='Ncomplete' if N else 'q17classes'
    data=read(IN/f'{name}.json')
    seen=defaultdict(list);m=Fr()
    assert len(data)==(292 if N else 70)
    for i,f in enumerate(data):
        P=mat(f['P'])/f['den'];M=mat(f['G'])
        assert gram(P,B)==M and abs(p.matdet(P))==(17**2 if N else 1)
        S=[P**-1*a*P for a in R]
        assert all(Z(a)for a in S)
        maps=[]
        for v in M:
            A=p.Mat([tr(a)*v for a in S])
            c=A*D**-1;assert Z(c)
            maps.append(tr(c))
        if N:
            F=p.lift(p.matker(p.Mod(tr(p.matconcat([tr(c) for c in maps])),17)))
            assert len(F)==4 and p.Mod(S[2]*F,17)==0
        label=kpair(M,S,20 if N else 10)
        F,T=qf.frame(M,S)
        for J in seen[label]:
            assert next(qf.isoms(J,M,S,True,T=T),None) is None
        seen[label].append(F)
        n=int(f['order'])
        assert n==sum(1 for w in qf.isoms(F,M,S,T=T))
        m+=Fr(1,n)
        if i%40==0:say(name,i,n,m)
    target=Fr(8903,1134)*(Fr(4914,290)if N else 1)
    assert m==target
    say(name,len(data),'checked mass',m)
if __name__=='__main__':
    assert __debug__
    p.allocatemem(1400000000,silent=True)
    check_model()
    check_class(True)
    check_class(False)
