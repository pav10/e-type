"""Integral flags yielding free rank-six/eight modules at conductor 17/13."""
from craig import *
from etype.core import _kron
def witt(r,k,rng):
    # A random split flag for the dot product over F_r (r=1 mod 4).
    assert r%4==1 and k%2==0
    i=next(a for a in range(r) if (a*a+1)%r==0)
    I=e(k);D=k//2
    L=p.Mod(p.Mat([I[j]+i*I[D+j] for j in range(D)]+[I[j]-i*I[D+j] for j in range(D-1,-1,-1)]),r)
    M=tr(L)*L
    todo=3*k
    while todo:
        u=p.Mod(col([rng.randrange(r) for _ in range(k)]),r)
        a=tr(u)*u
        if a==0:continue
        L=L-u*(tr(u)*L)*(2/a)
        todo-=1
    assert tr(L)*L==M
    return p.lift(L)
def lattice(F,V,aa):
    n=F.n;k=len(V);r=F.r
    a=min(aa)
    assert len(aa)==k and sum(aa)*2==k and max(aa)-a<n and sorted(aa)==aa
    B=(F.I-F.C)**a
    W=p.Mat([(F.I-F.C)**j*B[0] for j in range(n)])
    assert p.matdet(W)==p(r)**a or -p.matdet(W)==p(r)**a
    cs={}
    for b in set(aa):
        ct=sum(y<=b for y in aa)
        HB=p.mathnf(concat([p.Mat(list(V)[:ct]),r*e(k)]),4)[0]
        assert det(HB)==r**(k-ct)
        cs[b]=HB
    cols=[]
    for j in range(n):
        b=max(y for y in aa if y<=a+j)
        cols.append(_kron(cs[b],p.Mat(W[j])))
    C=concat(cols)
    G=gram(C,_kron(e(k),F.B))
    assert formok(G)
    L=p.qflllgram(G,1)
    C*=L;G=gram(L,G)
    M=F.gal(int(p.znprimroot(r)))
    H=C**-1*_kron(e(k),M)*C
    assert Z(H) and gram(H,G)==G
    assert Z(C**-1*_kron(e(k),F.C)*C)
    return G,H
def trial(r,ns,seed):
    F=Cyclo(r,r);k=96//F.n
    assert k*F.n==96
    dest=OUT/'craig96';dest.mkdir(exist_ok=True)
    rng=random.Random(seed)
    for index in range(ns):
        V=witt(r,k,rng)
        typ=index%6
        a=(1-F.n//2)
        if typ==0:
            vals=list(range(a,0,2))[:k//2]
        elif typ==1:vals=[a]*int(k//2)
        elif typ==2:vals=[a]*(k//2-1)+[0]
        elif typ==3:vals=[a]+[a+2]*(k//2-1)
        elif typ==4:vals=[a+1]+[a+1+j for j in range(1,k//2)]
        else:vals=sorted([a]+[rng.randint(a,0) for j in range(k//2-1)])
        if len(vals)!=k//2:vals += [0]*(k//2-len(vals))
        w=vals+[1-t for t in reversed(vals)]
        name=f'{r}-{seed}-{index}'
        path=dest/(name+'.json')
        if path.exists():continue
        G,H=lattice(F,V,w)
        val,x=short(G,8,25);via='direct'
        if val>8:
            # Evaluate the rank-48 fixed and anti-fixed lattices of complex conjugation.
            tau=H**(F.n//2)
            for op in (tau,-tau):
                U=p.matkerint(op-e(96))
                T=gram(U,G)
                s,y=short(T,8,26)
                if s<val:
                    val=s;x=list(map(int,U*col(y)));via='involution'
                if val<=8:break
        assert q(col(x),G)==val>0
        say(name,vals,val,via)
        mkout(path,dict(G=ml(G),norm=val,vector=x,m=r,V=ml(V),weights=w,block=25,via=via))
if __name__=='__main__':trial(*map(int,sys.argv[1:]))
