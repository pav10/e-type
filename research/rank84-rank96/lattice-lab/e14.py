"""Period coordinates for the order-three normalizer above 43."""
from base import *
from itertools import product
from collections import Counter
import numpy as np
cosets=[sorted({pow(3,i+14*k,43) for k in range(3)}) for i in range(14)]
def mult(i,j):
    a=Counter((x+y)%43 for x in cosets[i] for y in cosets[j])
    return [a[c[0]]-a[0] for c in cosets]
tab=[[mult(i,j) for j in range(14)] for i in range(14)]
def op(a):return mat([[sum(x*tab[i][j][k] for i,x in enumerate(a)) for j in range(14)] for k in range(14)])
def realop(a):
    A=op(a*2)
    return p.Mat([col((A[i]+A[i+7])[:7]) for i in range(7)])
def star(x):return list(x[7:])+list(x[:7])
def elm(A):return list(map(int,-A*col([1]*14)))
J=op([1]+[0]*13);R=realop([1]+[0]*6)
def facts():
    for x in [R,J]:
        f=p.charpoly(x);say('period',f,'index',p.nfinit(f)[3])
        h=p.bnfinit(f,1)
        say('class',h.bnf_get_cyc(),p.bnfcertify(h))
        if x==R:
            S=p.bnfsignunit(h)
            say('signs',S,p.matrank(p.Mod(p.matconcat([col([1]*7),(1-p(0))*((p.matrix(7,6,[1]*42)-S)/2)]),2)))
            t=p.znstar(43,1)
            print('zeta',p('f->lfun(f,-1)')(f))
def gram14(a):return (43*e(14)-3*p.matrix(14,14,[1]*196))*op(a)/43
def tensor_axis():
    A=np.array(ml(R),np.int64)
    m=np.linalg.eigvals(A)
    xx=np.stack([np.array(ml(realop([int(i==j) for j in range(7)]))) for i in range(7)])
    a,v=np.linalg.eig(A)
    M=np.linalg.inv(v)@xx@v
    assert np.max(abs(M-np.eye(7)*M))<1e-5
    return np.diagonal(M,axis1=1,axis2=2).real
def axes():
    # all a totally positive and real trace 129 in the real period basis
    tr0=129;Z=tensor_axis()
    # side lengths from inverse embedding matrix
    inv=np.linalg.inv(Z)
    lo=int(np.ceil(np.min(tr0*inv)-1e-6));hi=int(np.floor(np.max(tr0*inv)+1e-6))
    say('range',lo,hi)
    # recursively enumerate coordinate projections of the simplex.
    say('roots',Z[0])
    return lo,hi,Z
if __name__=='__main__':facts();axes()
