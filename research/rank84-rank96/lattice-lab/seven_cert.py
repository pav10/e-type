"""Record a single explicit vector for each integral binary Hermitian form
in the finite list for a 12-dimensional order-7 fixed space."""
from f7 import *
def generate():
    cert=[];hist={}
    z=p('z');K=p('K7')
    for a,t,N in enumerate_a():
        if t<8: continue
        if N==27:
            assert a==3
            vals=[(0,0)]
        else:
            assert N in (13,29,41)
            vals=itertools.product(range(N),repeat=2)
        for u,v in vals:
            b=u+z*v
            c=(3+b*p('cj7')(b))/a
            if not Z(p.Vec(p.lift(c))):continue
            g=p('G7')(a,b,c)
            assert det(g)==7**10*3**6 and is_even(g) and Z(21*g**-1)
            U=p.qflllgram(g,1)
            G=gram(U,g)
            x=U*p.qfminim(G,14,1,2)[2][0]
            m=int(q(x,g))
            assert 0<m<16
            hist[m]=hist.get(m,0)+1
            cert.append([coeff(a),u,v,[int(k) for k in x]])
    say('forms',len(cert),'bounds',hist)
    mkout(PR/'seven-witnesses.json',cert)
if __name__=='__main__': generate()
