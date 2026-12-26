from mixcore import *
def data(m=3):
    G,R,P=init('P',m)
    if m==2:
        # D_3 with residue F9. omega maps to 1 and J maps to i.
        q=mat([[1,0,0,0,1,1,0,0],[0,0,1,1,0,0,1,1]])
        w=mat([[1,1,0,0,1,1,-1,-1],[0,0,1,1,1,1,1,1]])
        K=p.lift(p.matker(p.Mod(w,3)))
        P=p.mathnf(p.matconcat([K,3*e(8)]))
        P*=p.qflllgram(gram(P,G),1)
        G,R=gram(P,G),[P**-1*a*P for a in R]
        assert all(Z(a)for a in R)
        u,g=aut(G,R)
        say('rank 2 modified aut',u,len(g),'min',p.qfminim(G)[1])
        assert u==720
    else:
        u,_=aut(G,R)
        say('rank 3 principal direct aut',u,len(submods(R)))
        for x in reversed(submods(R)):
            H,E,P=nb2(G,R,x)[0]
            if not p.qfminim(H,2,1)[0]:
                G,R=H,E;break
        else:raise ArithmeticError
        u,g=aut(G,R);say('rank 3 indecomposable aut',u,len(g))
        assert u==12096
    L,W,T=tensor(P)
    F,V=fixed(L,*T)
    say('rank',m,'Gram',p.factor(det(L)),'basis',L[0,0],'fixed',p.factor(det(F)),mv(F))
    dd=int(p.denominator(P))
    mkout(IN/f'Pnew{m}.json',dict(P=ml(P*dd),den=dd,R=list(map(ml,R)),aut=list(map(ml,g)),
                                order=u,G=ml(L),W=ml(W*dd),S=ml(T[0]),T=ml(T[1])))
if __name__=='__main__':
    p.allocatemem(1500000000,silent=True)
    data(2);data(3)
