from verify_two84 import *
from itertools import chain
def series_exps(t,c,n):
    r=[1]+[0]*(n-1)
    for v,e0 in zip(D,t):
        if not e0:continue
        ph,h,d,s=cusp(c,v)
        for j in range(d,n,d):
            a=s**(j//d)
            z=r.copy();y=1
            for k in range(1,(n-1)//j+1):
                y=y*(k-1-e0)*a//k
                if not y:break
                for l in range(k*j,n):z[l]+=y*r[l-k*j]
            r=z
    return r
def shadow(r,b,sm,c,n):
    m=(3*r-2*b)//4-sm
    q=(r+2*b)//4-sm
    T=[]
    for j in range(m+q+1):
        i=min(m,j)
        z=mix(U,V,i,j-i)
        t=mix(z,mix(X,Y,r-b,b),1,1)
        h=m+sm-i if c==2 else q+sm-(j-i)
        if h>=n:T.append(col([0]*n));continue
        a=(p(2)**r)*p(12)**(-i)*p(-4)**(i-j) if c==2 else p(2)**r*p(4)**(-j)
        T.append(col([0]*h+series_exps(t,c,n-h))*a)
    return tr(p.Mat(T))
def run(n=34):
    assert __debug__
    B=list(eta_lists(84,0,4,n))
    assert len(B)==77
    T,F,G,H=[tr(p.Mat([col(row[i]) for row in B])) for i in range(4)]
    F*=3**21;H*=3**21
    q=shadow(84,0,4,6,16)
    cases=[]
    for a,b in product([-1,1],repeat=2):
        M=tr(p.matconcat([T-a*F,T-b*G,T-H,p.Mat(list(T[:16]))]))
        X=p.matinverseimage(M,col([0]*(3*n)+[1]+[0]*15))
        if not len(X):continue
        cases.append((a,b))
        ids,h,k,m=([4,6,8,10],12,14,41) if a<0 else ([5,7,9],11,13,35)
        A=p.matconcat([X,p.matker(M)])
        assert len(A)==len(ids)+1
        Y=tr(A)*q
        R=p.Mat([e(len(A))[0]]+[Y[j] for j in ids])
        assert p.matdet(R)
        Z=R**-1*Y
        v=m*Z[h]+Z[k]
        assert Z[h][0]>0 and max(Z[h][1:])<0
        assert max(list(v))<0
        say("signs",a,b,"indices",ids,"rows",h,k,Z[h],Z[k],"negative combination",v)
    assert cases==[(-1,-1),(1,1)]
if __name__=='__main__':run()
