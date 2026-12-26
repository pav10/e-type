from seven84codes import *
import sys,itertools
def makeB():
    w=read(IN/'seven84codes.json')
    a,t,Q,G,D=[mat(w[k]) for k in ['a','t','Q','G','D']]
    C=[mat(R) for R in read(IN/'ct_normalizer.json')['1']]
    b=next(x for x in C if x*D==-D*x and x*x==-1)
    T=D*b
    assert T**2==-3
    for M in (D,T):
        orbit={str(x**-1*M*x) for x in C}
        print('orbit',len(orbit))
    def column(s):
        K=p.lift(p.matker(p.Mod(T-s,7)))
        return next(x for x in K if p.Mod(t**5*x,7)!=0)
    u,v=column(2),column(-2)
    B=p.Mat([t**k*v for k in range(6)])
    A=p.Mat([t**k*u for k in range(6)])
    v=p.lift(-p.Mod(B,7)*p.Mod(tr(A)*G*B,7)**-1*e(6)[5])
    Y=p.Mat([u,v]);U=p.lift(p.Mod(p.matconcat([t**k*Y for k in range(6)]),7))
    assert p.Mod(gram(U,G)-gram(Q,G),7)==0
    z=p.lift(p.Mod(U,7)**-1*Q)
    print(z)
    assert p.Mod(z[0],7)!=0
    w.update(b=ml(b),U=ml(U))
    mkout(IN/'seven84codes.json',w)
    R=np.loadtxt(OUT/'short7.txt',np.int64)
    B=arr(z)[4:,4:]
    data=np.column_stack([R[:,:9]]+[(R[:,1:9]@B.T*np.tile([pow(i,-1,7),i],4))%7 for i in (1,2,3)])
    np.savetxt(OUT/'short7B.txt',data,fmt='%d')
def orbs():
    A=list(itertools.product(range(1,7),range(7)))
    cands=set(itertools.product(range(4),repeat=7))
    rows=[]
    while cands:
        s=min(cands)
        images=set();stab=[]
        for a,b in A:
            for d in range(3):
                y=tuple((0 if (u:=s[(i*a+b)%7])==0 else 1+(u-1+d)%3) for i in range(7))
                images.add(y)
                if y==s and d==0:stab.append((a,b))
        cands.difference_update(images)
        rows.append((''.join(map(str,s)),len(images),len(stab)))
    print('cases',len(rows),Counter(v[2] for v in rows))
    mkout(IN/'colors7.json',rows)
if __name__=='__main__':makeB();orbs()
