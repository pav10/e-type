"""Induced order-13 and full factor symmetries of the P48n model."""
from base import *
from etype.core import _kron
def n48():
    K=(3,1)
    T,R=herm_to_z([[(2,0),(0,1)],[(1,-1),(2,0)]],K)
    Qt=p.qfauto([T,T*(2*R-1)])
    say('binary group',Qt[0])
    p('P=subst(polredbest(polcompositum(polcyclo(13),x^2-x+3)[1]),x,t);bn=bnfinit(P,1); et=Mod(nfroots(bn.nf,x^2-x+3)[1],P);ze=Mod(nfroots(bn.nf,polcyclo(13))[1],P);')
    F=p('ideal_lattices(bn,1,[et,ze],4)')
    for ind,r in enumerate(F):
        g=r[2];U=p.qflllgram(g,1); H=gram(U,g); J=U**-1*r[3][0]*U;Z13=U**-1*r[3][1]*U
        if len(H)!=24 or not formok(H) or count_short(H,2)>0:continue
        G0,_=tensor_OK(H,J,T,R,K)
        nr,_=bkz_shortest(G0,block=40,target=4)
        say('Leech',ind,nr)
        if nr!=6:continue
        A=p.qfauto([H,H*(2*J-1)])
        say('group',A[0])
        if int(A[0])<2000:continue
        L=_kron(J,e(4));M=_kron(e(24),R)
        W=p.mathnf(-(L+M-1)*(2*L-1))
        z=p.qflllgram(gram(W,_kron(H,T))/121,1)
        W*=z;G=gram(W,_kron(H,T))/121
        assert formok(G)
        def lift(B):
            g=p.matinverseimage(W,B*W)
            assert W*g==B*W and Z(g) and gram(g,G)==G
            return ml(g)
        genh=[lift(_kron(g,e(4))) for g in A[1]]
        gent=[lift(_kron(e(24),g)) for g in Qt[1]]
        Z3=lift(_kron(Z13,e(4)))
        mkout(IN/'P48.json',dict(G=ml(G),gensH=genh,gensT=gent,orderH=int(A[0]),orderT=int(Qt[0]),sigma=Z3,Leech=ml(H),Jh=ml(J),Z=ml(Z13),A=[ml(z) for z in A[1]],B=[ml(z) for z in Qt[1]],T=ml(T),R=ml(R)))
        return
    raise RuntimeError('Extremal model not identified')
if __name__=='__main__':n48()
