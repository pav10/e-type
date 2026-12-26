"""Binary Hermitian construction in the field of degree 14 and its 43:3 extensions."""
from e14 import *
from craig import block2,Cyclo
from functools import lru_cache
lam=[-1]+[0]*6+[1]+[0]*6
Lam=op(lam)
rho=elm(-Lam*Lam)
assert det(Lam)==43 and det(op(rho))==43**2
@lru_cache(None)
def genmul():
    return mat([[x for c in r for x in c] for r in tab])
def opfast(x):
    return p('''(x,t)->my(v=x~*t);matrix(14,14,i,j,v[14*(j-1)+i])''')(col(x),genmul())
def solutions(a,n):
    # For a prime norm 43*n, reduce the norm congruence in two finite factors.
    M=opfast(a*2)
    W=p.mathnf(Lam**-1*M)
    diag=[int(W[i,i]) for i in range(14)]
    assert math.prod(diag)==n**2*43
    assert p.isprime(n)
    Y=p.lift(p.matker(p.Mod(tr(M),n)))
    assert len(Y)==2
    C=p.lift(p.matinverseimage(p.Mod(tr(Y),n),p.Mod(e(2),n)))
    assert p.Mod(tr(Y)*C,n)==e(2)
    def val(z):return list(map(int,p.lift(p.Mod(z,n))))
    T=tr(Y)*col([-1]*14)
    l=next(k for k in range(2) if int(T[k])%n)
    def N(v):
        x=list(map(int,v))
        z=tr(Y)*opfast(x)*col(star(x))
        a=int(z[l])*pow(int(T[l]),-1,n)%n
        assert p.Mod(z-a*T,n)==0
        return a
    u,v=C[0],C[1]
    a2=N(u);c2=N(v);b2=(N(u+v)-a2-c2)%n
    if not c2:
        if not a2:v=u+v
        else:u,v=v,u
        a2=N(u);c2=N(v);b2=(N(u+v)-a2-c2)%n
    # -3 is a square mod 43. Fill the last residue via n times 1.
    root=next(k for k in range(43) if (k*k+3)%43==0)
    sq={w*w%n:w for w in range((n+1)//2)};Ninv=pow(n,-1,43);ci=pow(2*c2,-1,n)
    for x in range(n):
        disc=((b2*b2-4*c2*a2)*x*x-12*c2)%n
        if disc not in sq:continue
        for t in {sq[disc],-sq[disc]}:
            y=ci*(t-b2*x)%n
            w=x*u+y*v
            for s in [root,-root]:
                z=w-col([n*(((s-3*int(sum(w)))*Ninv)%43)]*14)
                # Small representative in the ideal.
                yield z-W*p.round(W**-1*z)
def frameobj(a,w):
    A=opfast(a*2)
    B=Lam*opfast(list(map(int,w)))
    b=elm(B)
    C=(3*opfast(rho)+B*opfast(star(b)))*A**-1
    assert Z(C) and Z(Lam**-1*C)
    c=elm(C);assert star(c)==c
    def g(m):
        Z=43*e(14)-3*p.matrix(14,14,[1]*196)
        return Z*m/43
    G=block2(g(A),g(B),tr(g(B)),g(C))
    assert Z(G) and is_even(G) and det(G)==3**14
    return G,b,c
def testaxes(number=1,limit=100000):
    T=time.monotonic()
    out=OUT/'E14';out.mkdir(exist_ok=True)
    c=0
    for m,(n,a) in enumerate(read(IN/'e14a.json')):
        if not p.isprime(n) or n>50000:continue
        dest=out/f'{m}.json'
        if dest.exists():continue
        hist=Counter();rows=[]
        t0=time.monotonic();t=0;Z=[]
        for w in solutions(a,n):
            G,b,v=frameobj(a,w)
            L=p.qflllgram(G,1);H=gram(L,G)
            ix=next((j for j in range(28) if H[j,j]<=4),None)
            if ix is not None:x=e(28)[ix]
            else:
                res=p.qfminim(H,4,1,2)
                x=res[2][0] if res[0] else None
            if x is None:
                say('rank 28 candidate',m,t,n,a,b,v)
                rows.append([list(map(int,w)),None])
                mkout(out/f'survivor{m}-{t}.json',dict(a=a,b=b,c=v,G=ml(H),L=ml(L)))
                hist[6]+=1
            else:
                assert q(x,H) in (2,4)
                rows.append([list(map(int,w)),list(map(int,L*x))])
                hist[int(q(x,H))]+=1
            t+=1
            if t>=limit:break
        say(m,n,t,hist,round(time.monotonic()-t0,2),round(time.monotonic()-T,2))
        mkout(dest,dict(n=n,a=a,rows=rows))
        c+=1
        if c>=number:break
if __name__=='__main__':testaxes(*map(int,sys.argv[1:]))
