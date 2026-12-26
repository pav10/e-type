"""Rational PSL2(17) cases for p=17 free. Requires cypari2."""
from verify_sl17 import *
from itertools import product
from binary17 import enumerate_actions
def extract(file,cubic=True):
    m=read('inputs/'+file+'.json')
    G,S,T=[mat(m[z]) for z in ('G','S','T')]
    I=p.matid(len(G))
    assert S**2==I and (S*T)**3==I and T**17==I and (T-I).matdet()!=0
    if cubic:
        R=mat(m['rho'])
        assert R**3-3*R+I==0 and R*T==T*R and S*R==R*S and tr(R)*G==G*R
        Q=G*(2*I-R)**-1
    else:Q=G
    assert gram(S,Q)==gram(T,Q)==Q and tr(Q)==Q
    assert p.denominator(Q)==1 and all(Q[i,i]%2==0 for i in range(len(Q)))
    assert p.qfsign(Q)==[len(Q),0]
    assert Counter(map(int,p.matsnf(Q)))==({1:23,17:25} if cubic else {1:11,17:5})
    if cubic:return Q,S,T,R
    return Q,S,T
def verify_cubic():
    Q,S,T,R=extract('psl17-1')
    I=p.matid(48)
    Z=p.Mod(Q,17)
    W=p.matker(Z)
    lines=[]
    for l,a in ((7,7),(13,15),(14,3)):
        assert len(p.matker(p.Mod(R-l*I,17)))==16
        H=W*p.matker((R-l*I)*W)
        assert len(H)==a
        lines.append(H)
    todo=set(product((4,-4),repeat=3))
    for choices,v in read('proofs/psl17.json'):
        todo.remove(tuple(choices))
        x,y=p.Col(v[:48]),p.Col(v[48:])
        assert Z*x==Z*y==0
        assert tr(x)*Q*x+tr(y)*Q*y==8*17**2
        A=p.matconcat(lines)
        B=p.matconcat([s*z for s,z in zip(choices,lines)])
        t=p.matinverseimage(A,p.Mod(x,17))
        assert A*t==p.Mod(x,17) and B*t==p.Mod(y,17)
        assert (S*T**5)*x==x and (S*T**5)*y==y
    assert not todo
    acts=list(enumerate_actions())
    assert acts and all(k==2 for k,M in acts)
    print('Degree-48 rational constituent twice. All eight choices have a vector of norm 8.')
def verify_rational():
    Q,S,T=extract('psl17q--1',False)
    w=p.Col(read('proofs/psl17q.json'))
    assert tr(w)*Q*w==6
    print('Degree-16 rational constituent six times. The common sublattice has a vector of norm 6.')
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    verify_rational()
    verify_cubic()
