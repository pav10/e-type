from Pfinal import *
def check(a,idx,order=3):
    G,S,T,V,D,B,W=rad(3)
    M=V*tr(mat(a))
    K=p.mathnf(p.matconcat([M,S*M,17*e(len(G))]))/17
    H=gram(K,G)
    assert is_even(H) and det(H)==1
    Z0=p.qflllgram(H,1);K*=Z0;H=gram(K,G)
    if order==3:
        g=S*T
        if g**3==-1:g=-g
    else:g=next((S*T**i)**2 for i in range(1,17) if (S*T**i)**9==-1 and (S*T**i)**3!=-1)
    e0=K**-1*sum(g**i for i in range(order))*K
    assert Z(e0)
    J=p.matkerint(e0)
    N=gram(J,H)
    say(idx,order,'perp',len(J),p.factor(det(N)))
    n,v=bkz_shortest(N,block=46,target=8,input_coords=True,verbose=True)
    w=17*K*J*col(v)
    assert Z(w) and q(w,G)==289*n
    say(idx,'norm',n)
    mkout(OUT/f'Pperp{idx}-{order}.json',dict(A=a,n=n,w=list(map(int,w))))
    return n
if __name__=='__main__':
    p.allocatemem(1500000000,silent=True)
    for i,a in enumerate(read(OUT/'PSurv.json')[::4]):
        if check(a,i)>8:check(a,i,9)
