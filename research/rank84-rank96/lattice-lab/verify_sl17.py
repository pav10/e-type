"""Exact SL2(17) computation. Requires cypari2, no search or lattice reduction."""
from pathlib import Path
from collections import Counter
import json
from cypari2 import Pari
p=Pari();p.allocatemem(650000000,silent=True)
root=Path(__file__).resolve().parent
def read(x):return json.loads((root/x).read_text())
def mat(rows):return p.matrix(len(rows),len(rows[0]),sum(rows,[]))
def tr(x):return x.mattranspose()
def gram(B,G):return tr(B)*G*B
def verify():
    I=p.matid(96)
    X=read('inputs/sl17.json')
    S,T,G,R=[mat(X[q]) for q in ('S','T','G','rho')]
    assert S**2==-I and T**17==I and (T-I).matdet()!=0
    assert R**3-3*R+I==0 and S*R==R*S and R*T==T*R
    assert tr(R)*G==G*R
    Q=G*(2*I-R)**-2
    assert gram(S,Q)==gram(T,Q)==Q and Q==tr(Q)
    assert p.denominator(Q)==1 and all(Q[i,i]%2==0 for i in range(96))
    assert p.qfsign(Q)==[96,0]
    assert Counter(map(int,p.matsnf(Q)))==Counter({1:76,17:20})
    print('M integral and even, discriminant 17^20')
    od=read('inputs/end17.json')
    E=list(map(mat,od['basis']))
    qi=Q**-1
    D=mat(od['E'])
    for j,u in enumerate(E):
        assert u*S==S*u and u*T==T*u
        a=qi*tr(u)*Q
        for k,v in enumerate(E):assert p.trace(a*v)==16*D[j,k]
    assert p.matdet(D)==3**18
    units=set()
    for w in od['units']:
        u=sum(x*h for x,h in zip(w,E) if x)
        assert gram(u,Q)==Q
        for s in [1,-1]:units.add(tuple(s*j for j in w))
    assert len(units)==36
    print('Twelve endomorphisms commuting with the group, trace determinant 3^18 and 36 norm-one units')
    Y=p.Mod(Q,17)
    U=p.matker(Y)
    assert len(U)==20
    lines={}
    for k,a in [(7,0),(13,6),(14,4)]:
        assert len(p.matker(p.Mod(R-k,17)))==32
        W=U*p.matker((R-k)*U)
        assert len(W)==2*a
        if not a:continue
        F=W*p.matker((T-I)*W)
        assert len(F)==2
        lines[k]=[]
        for i in range(18):
            f=F[0]+i*F[1] if i<17 else F[1]
            L=p.Mat(f)
            while True:
                C=p.matconcat([L,S*L,T*L])
                J=p.matindexrank(C)[1]
                if len(J)==len(L):break
                L=p.Mat([C[int(j)-1] for j in J])
            assert len(L)==a
            assert p.Mod(gram(p.lift(L),Q),17**2)==0
            assert len(p.matker((T-I)*L))==1
            lines[k].append(L)
    print('18 stable isotropic choices in each radical')
    todo={(i,j) for i in range(18) for j in range(18)}
    cnt=Counter()
    for i,j,n,w in read('proofs/sl17fixed.json'):
        todo.remove((i,j))
        z=p.Col(w)
        assert n in (6,8) and tr(z)*Q*z==289*n
        L=p.matconcat([lines[13][i],lines[14][j]])
        assert len(L)==10
        assert p.Mod(gram(p.lift(L),Q),289)==0
        assert p.matrank(p.matconcat([L,p.Mat(z)]))==10
        cnt[n]+=1
    assert not todo
    print('324 even unimodular gluings verified',cnt)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    verify()
