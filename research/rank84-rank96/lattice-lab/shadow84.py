from two84 import *
def cusp(c,v):
    g=gcd(c,v);h=v//g;C=c//g;B=int(c==2);w=12//gcd(12,c*c)
    d0=pow(h,-1,C)
    b0=(h*d0-1)//C
    t=g*B-b0
    shift=Q(t,h)
    ph=Q(h+d0,12*C)-sum((Q(i,C)-Q(1,2))*(Q(i*d0%C,C)-Q(1,2)) for i in range(1,C))-Q(1,4)+shift/12
    assert g*w%h==0 and shift.denominator<=2
    return ph,h,g*w//h,(-1)**int(shift*2%2)
def factor(c,r):
    c0=Q(1);e=0;h=0;v=0
    for x,d in zip(r,D):
        a,b,n,s=cusp(c,d)
        c0*=Q(b)**(-x)
        e+=x*a
        h+=Q(x*n,24)
        if n==1:v-=x*s
    t=Q(math.isqrt(c0.numerator),math.isqrt(c0.denominator))
    if t*t!=c0:t=("sqrt",c0)
    return e,t,h,v
if __name__=='__main__':
 for c in (2,6):
    for t in (U,V,X,Y):print(c,t,factor(c,t))
@lru_cache(None)
def extra(r,b):
 h2=(3*r-2*b)//4-2;h6=(r+2*b)//4-2
 u=2**r;z=[[] for _ in range(4)]
 for n in range(h2+h6+1):
    i=min(n,h2);j=n-i
    a=(p(2)**r)*p(12)**(-i)*p(-4)**(-j)
    t=p(2)**r*p(4)**(-n)
    for d in (0,1):
        def v(a,x,m):return (1 if d==x else m if d==x+1 else 0)*a
        z[d].append(v(a,h2-i,3*n));z[d+2].append(v(t,h6-j,-n))
 return z
@lru_cache(None)
def prep(r,b,n=18):
    B=list(eta_lists(r,b,2,n))
    if not B:return None
    lock=[(h,i) for h in range(4) for i in range(8)]
    un=[(h,i) for i in range(8,n) for h in (2,3,0,1)]
    seq=lock+[(4,2),(4,3),(5,2),(5,3)]+un
    M=p.Mat([col([row[h][i] for row in B]) for h,i in lock]+list(map(col,extra(r,b)))+[col([row[h][i] for row in B]) for h,i in un])
    piv=[int(i)-1 for i in p.matindexrank(M)[1]]
    assert len(piv)==len(B)
    J=p.Mat([M[i] for i in piv])**-1*M
    return J,seq,piv
def targets(r,a,s,n=18):
    b=a%2;pre=prep(r,b,n)
    if pre is None:return
    J,seq,piv=pre
    U=[j for j in piv if j>=36]
    u=p(3)**((a-b)//2);t=p(2)**((s-r)//2)
    for v,w in product([1,-1],repeat=2):
        if r==s and v!=1:continue
        if r==s and w!=1:continue
        c=[p(1),v*u,w*t,u*t]
        if r==s:assert c[0]==c[2] and c[1]==c[3]
        h=[1/c[i] if j==0 else 0 for i,j in seq[:32]]
        K=p.Mat([e(len(piv))[j]/c[seq[i][0]] for j,i in enumerate(piv) if i in U]) if U else None
        sv=[(0,0),(2,0),(-2,0),(0,2),(0,-2)]
        X=list(product(sv,repeat=2))
        cc=[h+[x/u for x in x0]+list(y0) for x0,y0 in X]
        g=p.Mat([col([y[i] if i<36 else 0 for i in piv]) for y in cc])
        W=tr(p.matconcat([g,K]) if U else g)*J
        valid=list(range(25))
        for i in range(36):
            if i in piv:continue
            valid=[k for k in valid if W[k,i]==cc[k][i]]
        if not valid:continue
        M=p.Mat([x for x in W[36:]])
        idx={seq[i]:i-36 for i in range(36,len(seq))}
        T=[p.Mat([c[j]*M[idx[(j,i)]] for i in range(8,n)]) for j in range(4)]
        C=p.matconcat(T+[T[0]-T[2],T[1]-T[3]])
        for col0 in C:
            if len(col0)==25 or max(col0[25:])<=0:valid=[k for k in valid if col0[k]>=0]
        for j in valid:
            if len(U)==0 and any(int(y[j])%2 or y[j]%2!=0 for y in C):continue
            rows=p.Mat([e(25+len(U))[i] for i in [j]+list(range(25,25+len(U)))])
            A=tr(rows)*C
            yield (v,w,X[j]),[seq[i] for i in U],A
def scan():
    A=read(OUT/'prime-types84.json')['2']
    for r in range(34,43):
        good=[]
        for s,aa in A[str(r)]:
            for a in aa:
                if a>r//2:continue
                z=[(v,w,x) for (v,w,x),l,C in targets(r,a,s)]
                if z:good.append((s,a,len(z)))
        say(r,len(good),good)
