from Pplanes import *
from etype.core import bkz_shortest
def extra(A,m=3):
    G,S,T,V,D,B,W=rad(m)
    out=[]
    for i,a in enumerate(A):
        M=V*tr(mat(a))
        K=p.mathnf(p.matconcat([M,S*M,17*e(len(G))]))/17
        H=gram(K,G)
        assert is_even(H) and det(H)==(1 if m==3 else 3**32)
        assert Z(K**-1*T*K) and Z(K**-1*S*K)
        Z0=p.qflllgram(H,1);H=gram(Z0,H);K*=Z0
        n,x=bkz_shortest(H,block=50,verbose=True,target=8,input_coords=True)
        w=17*K*col(x)
        assert Z(w) and q(w,G)==289*n
        say(i,'norm',n)
        out.append(dict(A=a,n=n,w=list(map(int,w))))
        mkout(OUT/f'Pstrong{m}.json',out)
    return out
if __name__=='__main__':
    p.allocatemem(1000000000,silent=True)
    extra(read(OUT/'PSurv.json')[::4])
