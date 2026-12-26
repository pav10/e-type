"""All the PSL(2,17) split binary gluings in the cusp representation."""
from psl17mod import *
from itertools import product
def run():
    Q,S,T,R=data(1)
    assert det(Q)==17**25 and is_even(Q) and Z(17*Q**-1)
    W=[]
    for l in [7,13,14]:
        Y=p.matker(p.Mod(R-l,17))
        V=Y*p.matker(p.Mod(Q,17)*Y)
        W.append(p.lift(V))
    assert list(map(len,W))==[7,15,3]
    # S^2=(ST)^3=1. Find order-3 and order-4 elements to probe short vectors.
    elems={}
    for m in range(1,17):
        j=S*T**m
        for k in range(1,19):
            if j**k==e(48):
                if k not in elems:elems[k]=(j,m)
                break
    say({k:(m,len(p.matker(j-1))) for k,(j,m) in elems.items()})
    G=dsum(Q,Q)
    out=[]
    for signs in product((4,-4),repeat=3):
        A=p.matconcat([p.Mat([col(list(v)+list(i*v)) for v in x]) for i,x in zip(signs,W)])
        B=p.mathnf(p.matconcat([17*e(96),A]),4)[0]/17
        H=gram(B,G);assert formok(H)
        for k in (8,4,3,2,1):
            if k not in elems and k!=1:continue
            j,m=elems.get(k,(e(48),0))
            U=B**-1*dsum(j,j)*B
            assert Z(U)
            F=p.matkerint(U-1) if k!=1 else e(96)
            Y=gram(F,H)
            if len(Y)<=40:
                res=p.qfminim(Y,8,1,2)
                if not res[0]:continue
                w=res[2][0]
            else:
                n,v=bkz_shortest(Y,block=32,target=8,input_coords=True)
                if n>8:continue
                w=col(v)
            z=17*B*F*w
            nn=q(z,G)/17**2
            assert Z(z) and 0<nn<=8
            say(signs,k,m,nn)
            out.append([list(signs),list(map(int,z))])
            break
        else:say(signs,'not resolved')
    mkout(PR/'psl17.json',out)
if __name__=='__main__':run()
