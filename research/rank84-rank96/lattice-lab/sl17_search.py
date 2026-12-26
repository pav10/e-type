from sl17_local import *
from craig import short
def fixed_base(Q,S,T,r,L,R):
    # Choose a generator of the nonsplit torus and compute its fixed lattice.
    a=next(i for i in range(1,17) if (S*T**i)**9==-e(96) and (S*T**i)**3!=-e(96))
    tor=(S*T**a)**2
    say('torus',a)
    W=p.matkerint(tor-1);A=gram(W,Q)
    say('order 9',len(W),p.factor(det(A)),mv(A))
    h=tor**3;assert h**3==e(96)
    V=p.matkerint(h-1);B=gram(V,Q)
    v=p.qflllgram(B,1);V*=v;B=gram(v,B)
    data=[]
    for spaces0 in (L,R):
        li=[]
        for C in spaces0:
            Y=p.Mod(C,17)
            assert len(p.matker((tor-1)*Y))==0
            Z1=Y*p.matker((h-1)*Y)
            assert len(Z1)==2
            T0=p.matinverseimage(p.Mod(V,17),Z1)
            assert V*T0==Z1
            li.append(p.lift(T0))
        data.append(li)
    say('order 3',len(V),p.factor(det(B)))
    return V,B,*data
def fixed_search(Q,S,T,r,L,R):
    V,B,A,D=fixed_base(Q,S,T,r,L,R)
    start=time.monotonic();hits=Counter();out=[]
    for i,U in enumerate(A):
        for j,W in enumerate(D):
            M=p.mathnf(p.matconcat([17*e(len(B)),U,W]),4)[0]/17
            G=gram(M,B)
            assert Z(G)
            Y=p.qflllgram(G,1);H=gram(Y,G)
            n,w=short(H,8,20)
            if n>8:
                r1,m,ww=p.qfminim(H,8,1)
                if not r1:hits[None]+=1;continue
                w=ww[0];n=int(q(w,H))
            else:w=col(w)
            t=17*V*M*Y*w
            assert Z(t) and 0<q(t,Q)==289*n<=8*289
            out.append([i,j,n,list(map(int,t))])
            hits[n]+=1
        say(i,len(out),dict(hits),round(time.monotonic()-start,2))
        mkout(PR/'sl17fixed.json',out)
    return out
if __name__=='__main__':
    fixed_search(*options())
