from e14 import *
from itertools import product
def generator():
    f=p.charpoly(R);K=p.bnfinit(f,1)
    A=p.Mat([-R**i*col([1]*7) for i in range(7)])
    a=p.bnfisprincipal(K,p.idealprimedec(K,7)[0])[1]
    w=p.nfbasistoalg(K,a)
    U=K.bnf_get_fu();X=tensor_axis()
    def coeff(z):
        v=A*col(list(p.Vecrev(p.lift(z),7)));assert Z(v)
        return list(map(int,v))
    for i in product([0,1],repeat=6):
        z=w
        for j,t in enumerate(i):
            if t:z*=U[j]
        if p.norm(z)<0:z=-z
        v=coeff(z)
        if np.min(v@X)>0:break
    x=[1]
    for u in U:x=[q*u**j for j in [-2,0,2] for q in x]
    while True:
        y=min((z*b for b in x),key=lambda y:p.trace(y)+p.trace(7/y))
        if p.trace(y)+p.trace(7/y)>=p.trace(z)+p.trace(7/z):break
        z=y
    print('beta',coeff(z),'values',coeff(z)@X,'7/beta',coeff(7/z),'values',coeff(7/z)@X)
if __name__=='__main__':generator()
