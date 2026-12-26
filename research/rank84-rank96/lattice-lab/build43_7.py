"""Construct C43:C7 invariant rank 84 lattices from the sextic constituents."""
from e6flags import *
from functools import lru_cache
@lru_cache(maxsize=1)
def cyclo():
    F=Cyclo(43,43)
    powers=[F.I]
    for _ in range(42):powers.append(powers[-1]*F.C)
    eta=[sum(powers[i] for i in c) for c in cosets]
    return F,eta
def prep(obj):
    F,eta=cyclo()
    def comp(a):return sum(i*q0 for i,q0 in zip(a,eta))
    pi=comp(PI);rho=comp(RHO)
    assert pi**2==-rho
    H=block2(comp(obj['a']*2),comp(obj['b']),comp(star(obj['b'])),comp(obj['c']))
    O=0*F.I;Z0=pi**-1*F.S
    D=block2(O,Z0,-Z0,O)*H
    Q=dsum(F.B,F.B)*H
    assert Q==tr(Q) and gram(D,Q)==3*Q
    return Q,D
def build(F,Q,D,i,t):
    # t=43 is the line at infinity
    V=F.power(i-6);W=F.power(-i);O=0*F.I
    B=block2(V,O,t*V,W) if t!=43 else block2(O,W,V,O)
    g=gram(B,Q)
    assert formok(g,3)
    L=p.qflllgram(g,1)
    A=B*L;G=gram(L,g)
    Ai=A**-1
    U=Ai*D*A*G**-1
    assert dualok(G,U)
    gal=F.gal(4)
    assert Z(Ai*dsum(F.C,F.C)*A) and Z(Ai*dsum(gal,gal)*A)
    return G,U,A
def test(k,obj,i,t,F,Q,D,block):
    dest=OUT/'Frob43_7';dest.mkdir(exist_ok=True)
    f=dest/f'{k}-{i}-{t}.json'
    y=read(f) if f.exists() else {}
    if y and (y['norm']<16 or y['block']>=block):return
    tic=time.monotonic()
    G,U,A=build(F,Q,D,i,t)
    m,w=short(G,14,block)
    v=43*A*col(w)
    assert Z(v) and 0<q(v,Q)==43**2*m and q(col(w),G)==m
    if not y or y['norm']>=m:
        y=dict(G=ml(G),U=ml(U),norm=m,vector=w,cyclo=list(map(int,v)),rep=k,i=i,t=t)
    else:assert y['G']==ml(G)
    y.update(block=block)
    say(k,i,t,m,round(time.monotonic()-tic,3))
    mkout(f,y)
def run(k,block=24,start=0,step=1,allcases=0):
    obj=forms()[k];F,eta=cyclo();Q,D=prep(obj)
    tests=[(3,0)]+[(i,t) for t in (range(44) if allcases else [orb[0] for orb in read(IN/'e6orbs.json')[k]['orbits']]) for i in [2,1,0]]
    for i,t in tests[start::step]:test(k,obj,i,t,F,Q,D,block)
if __name__=='__main__':run(*map(int,sys.argv[1:]))
