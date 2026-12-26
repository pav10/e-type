"""Coxeter–Todd structures centralizing an Eisenstein action."""
from base import *
def ct(d,m=9):
    N,t=K=Kd(d)
    assert p.isfundamental(-d)
    path=IN/f'CT-d{d}-m{m}.json'
    if path.exists():return
    p(f'P=polcompositum(polcyclo({m}),x^2-{t}*x+{N})[1]; ')
    if p.poldegree(p('P'))!=12:return
    p(f'P=subst(polredbest(P),x,t);bn=bnfinit(P,1); et=Mod(nfroots(bn.nf,x^2-{t}*x+{N})[1],P);wo=Mod(nfroots(bn.nf,x^2+x+1)[1],P);rho=1+2*wo')
    raw=p('ideal_lattices(bn,rho,[et,rho],64)')
    found=[];seen=[]
    for v in raw:
        g=v[2];j,r=v[3]
        if not formok(g,3):continue
        B=p.qflllgram(g,1);G=gram(B,g);J=B**-1*j*B
        if mv(G)<4: continue
        D=B**-1*r*B
        assert is_structure(G,J,K) and D*J==J*D and D**2==-3*e(12)
        assert dualok(G,D*G**-1) and count_short(G,4)==756
        if reprclass(G,J,K,seen):
            found.append(block(G,J,'CT',D=ml(D),d=d,m=m))
    mkout(path,found)
    say('CT',d,m,len(raw),'good',len(found))
if __name__=='__main__':
    for d in map(int,sys.argv[1:]):
        ct(d)
