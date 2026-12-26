"""Check sextic descent using exact local counts and integer certificates."""
from e6 import *
from craig import block2,Cyclo
from pathlib import Path
dir6=PR/'e6'
def getaxes():
    return [read(dir6/f'axis-{i}.json')[0] for i in range(52)]
def axis_cover(axes):
    # Class numbers, unit signatures, and integrality of the normal bases.
    J=op([1]+[0]*5);E=p.bnfinit(p.charpoly(J),1)
    assert E.bnf_get_no()==NF.bnf_get_no()==1 and p.bnfcertify(E)==p.bnfcertify(NF)==1
    assert p.nfdisc(p.charpoly(J))==-43**5 and p.nfdisc(f)==43**2
    assert p.trace(U)==-1
    # The three conjugates of a unit have independent signatures if just one sign is negative.
    for u in NF.bnf_get_fu():
        t=u if p.norm(u)<0 else -u
        if not ftpos(-t):break
    else:raise AssertionError
    prescribed={ikey(a) for a in axes}
    done=set()
    roots=0
    for a,n,W in positive(86):
        for z in divisors_ideal(a,norm_only=True):
            y=ikey(z)
            if y in done:continue
            done.add(y)
            if y in prescribed:continue
            B=gram6(z*2)
            root=p.qfminim(B,2,1,2)[2][0]
            assert q(root,B)==2
            roots+=1
    assert prescribed<=done
    say('Positive trace 86',len(list(positive(86))),'ideal divisors up to Galois',len(done),'axes used',len(axes),'others with roots',roots)
def count_w(a):
    # |{ w mod a/P : 3+w*conj(w) in a }| using the three local types.
    fac=p.idealfactor(NF,toF(a));n=1
    for ideal,m in zip(fac[0],fac[1]):
        m=int(m);q0=int(ideal[0]);r=int(p.idealnorm(NF,ideal))
        if q0==43:n*=2*r**(m-1)
        elif q0==3:
            assert r==27
            if m>1:return 0
        else:
            deg=int(p.znorder(p.Mod(q0,43)))
            fE=deg//math.gcd(deg,7)
            fF=deg//math.gcd(deg,14)
            assert q0**fF==r
            n*=r**(m-1)*(r-1 if fE==fF else r+1)
    return n
def big(obj):
    b=gram6(obj['b'])
    return block2(gram6(obj['a']*2),b,tr(b),gram6(obj['c']))
def check_forms(axes):
    reps=[big(obj) for obj in read(dir6/'reps.json')]
    assert len(reps)==2
    J=dsum(op([1]+[0]*5),op([1]+[0]*5))
    Jg=[dsum(op([int(j==i) for i in range(6)]),op([int(j==i) for i in range(6)])) for j in range(6)]
    total=Counter()
    for i,a in enumerate(axes):
        b,rows=read(dir6/f'axis-{i}.json');assert b==a
        assert len(rows)==count_w(a),(i,count_w(a),len(rows))
        A=op(a*2)
        assert ftpos(toF(a)) and Z(A*P**-1)
        wt=p.mathnf(A*P**-1)
        used=set();T=gram6(a*2)
        for w,*v in rows:
            assert len(w)==6 and all(0<=c<wt[k,k] for k,c in enumerate(w))
            assert tuple(w) not in used
            used.add(tuple(w))
            B=list(map(int,P*col(w)))
            C=(3*op(RHO)+op(B)*op(star(B)))*A**-1
            assert Z(C) and Z(P**-1*C)
            c=elm(C);assert c==star(c)
            t=gram6(B)
            H=block2(T,t,tr(t),gram6(c))
            if len(v)==1:
                assert q(col(v[0]),H)==2
                total['root']+=1
            else:
                k,s,x=v;R=mat(x)
                assert abs(det(R))==1 and gram(R,reps[k])==H and J*R==R*Jg[s]
                total[k]+=1
    say('All off-diagonal residues',sum(total.values()),total)
def check_flags():
    F=Cyclo(43,43)
    eta=[sum(F.C**j for j in h) for h in cosets]
    def mult(x):return sum(int(b)*t for t,b in zip(eta,x))
    out=read(dir6/'flags.json');reps=read(dir6/'reps.json')
    assert len(out)==len(reps)==2
    for idx,(flags,obj) in enumerate(zip(out,reps)):
        a,b,c=[obj[q] for q in ('a','b','c')]
        A=mult(a*2);B=mult(b);C=mult(c)
        assert A*C-B*mult(star(b))==3*mult(RHO)
        G=dsum(F.B,F.B)*block2(A,B,mult(star(b)),C)
        assert tr(G)==G and p.qfsign(G)==[84,0]
        remaining={(i,t) for i in range(3) for t in range(44)}|{(3,0)}
        hist=Counter()
        # A vector is supplied with denominator 43. For membership one may
        # multiply by a given power of 1-zeta and test integrality directly.
        Z0=[(F.I-F.C)**i for i in range(7)]
        for i,t,v in flags:
            remaining.remove((i,t))
            z=col(v)/43;w=q(z,G)
            assert w in (2,4,6,8,10,12,14)
            x=col(z[:42]);y=col(z[42:])
            if t==43:x,y,t=y,x,0
            assert Z(Z0[6-i]*x) and Z(Z0[i]*(y-t*x))
            hist[int(w)]+=1
        say('Flags for model',idx,len(flags),hist)
        assert not remaining
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    axes=getaxes()
    if len(sys.argv)==1 or 'axes' in sys.argv:axis_cover(axes)
    if len(sys.argv)==1 or 'forms' in sys.argv:check_forms(axes)
    if len(sys.argv)==1 or 'flags' in sys.argv:check_flags()
