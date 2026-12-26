from ns17basefix import *
def ell(i):
    G,H,z,y,Q,O,pi=common()
    f=info()[i];M=mat(f['P'])/f['den'];m=mat(f['G'])
    # quotient minimal vector directions by their quaternionic spans and symmetries
    A=p.qfminim(m,8,1000)[2]
    aut=group(i)
    X=basis(i)
    h=gram(X,H)
    g0=initial()[1]
    seen=set()
    for l,x in enumerate(A):
        if str(x) in seen:continue
        row=tr(x)*m
        w=M*x
        C=tr(p.matconcat([tr(sum(y*k for y,k in zip(w[4*j:4*j+4],O)))for j in range(3)]))
        for u in aut:
            b0=u*x
            for k in [0,1,2]:
                v=M**-1*(g0[1]**k)*M*b0
                seen.add(str(v));seen.add(str(-v))
        if q(x,m)>6:continue
        K=p.matkerint(tr(C)*H*X)
        A0=gram(K,h)
        n,v=bkz_shortest(A0,block=43,target=8,input_coords=True)
        say('perp',i,l,p.factor(det(A0)),n)
        if n<=8:return record(i,K*col(v),'rank-two perpendicular')
    say('no rank two found',i)
if __name__=='__main__':
    p.allocatemem(1000000000,silent=True)
    for i in [65,40]:ell(i)
