from shadow84 import *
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
def go(n=34):
    t=time.time()
    B=list(eta_lists(84,0,4,n))
    C,E,Q,R=[tr(p.Mat([col(row[i]) for row in B])) for i in range(4)]
    E*=3**21;R*=3**21
    h=shadow(84,0,4,6,24)
    l=3**21*shadow(84,0,4,2,24)
    say('generated',time.time()-t)
    for a,b in product([-1,1],repeat=2):
        M=p.matconcat([C-a*E,C-b*Q,C-R,p.Mat(list(C[:16]))])
        Y=col([0]*(3*n)+[1]+[0]*15)
        J=p.matinverseimage(tr(M),Y)
        if not len(J):continue
        K=p.matker(tr(M));say('sign',a,b,'free',len(K))
        for sign in [1,-1]:
            P=tr(p.matconcat([M,h-sign*l]))
            y=col(list(Y)+[0]*len(h))
            x=p.matinverseimage(P,y)
            if not len(x):continue
            A=p.matconcat([x,p.matker(P)])
            q0=tr(A)*h
            picks=[];T=[e(len(A))[0]]
            for j,z in enumerate(q0):
                if len(T)==len(A):break
                if p.matrank(p.Mat(T+[z]))>len(T):T.append(z);picks.append(j)
            say('shadow',sign,picks)
            assert len(T)==len(A)
            U=p.Mat(T)**-1*tr(A)
            HH=U*h;WW=U*C
            say('H',list(HH[4:16]))
            say('W',list(WW[16:21]))
            for t in [1,-1]:
                for d in [0]+[i for i,k in enumerate(picks,1) if k<8]:
                    small=sum(k<8 for k in picks)
                    def eval0(z):return [z[0]+(2*t*z[d] if d else 0)]+[t*x for x in z[small+1:]]
                    constraints=[eval0(z) for z in WW]+[eval0(t*z) for z in HH]
                    if any(max(z)<=0 and z[0]<0 for z in constraints):continue
                    say('OPEN',sign,t,d,constraints[16:18],constraints[len(WW)+8:len(WW)+14])
if __name__=='__main__':go()
