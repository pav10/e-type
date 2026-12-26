"""Classify possible 12-dimensional fixed lattices with a commuting
fixed-point-free 7 and det = 3^6 * 7^10. The binary Hermitian determinant is 3."""
import itertools
from base import *
p("K7=nfinit(polcyclo(7));z=Mod(x,polcyclo(7));b7=z+z^-1;c7=z^2+z^-2")
p("cj7(a)=subst(lift(a),x,1/z)")
p("G7(a,b,c)=my(M=[a,b;cj7(b),c]);matrix(12,12,i,j,trace(M[(i-1)\\6+1,(j-1)\\6+1]*z^(j-i+6*((i-1)\\6-(j-1)\\6))))")
p("rep7(a)=my(D=idealhnf(K7,a),R=List());forvec(v=vector(6,j,[0,D[j,j]-1]),my(b=nfbasistoalg(K7,v~),c=(3+b*cj7(b))/a);if(denominator(Vec(lift(c)))==1,listput(R,[b,c])));Vec(R)")
def enumerate_a():
    seen=set()
    for t in range(1,12):
        for y,z in itertools.product(range(-7,8),repeat=2):
            if (t+y+z)%3:continue
            x=(t+y+z)//3
            a=p(f"Mod({x},K7.pol)+({y})*b7+({z})*c7")
            if p.trace(a)!=2*t or p.trace(a**2)>=2*t*t:continue
            norm=(2*t**3-3*t*int(p.trace(a**2))+2*int(p.trace(a**3)))//12
            if norm<=0:continue
            assert norm**2==int(p.norm(a))
            key=str(p('idealhnf')(p('K7'),a))
            if key in seen:continue
            seen.add(key)
            yield a,t,norm
def coeff(a):return list(map(int,p.Vecrev(a.lift(),6)))
def main():
    reps=list(enumerate_a())
    say('a',len(reps),'classes',[(t,n) for a,t,n in reps])
    records=[];stats={}
    for a,t,N in reps:
        if t<8:continue
        raw=p('rep7')(a)
        for b,c in raw:
            g=p('G7')(a,b,c)
            assert is_even(g) and det(g)==7**10*3**6 and Z(21*g**-1)
            G=lll(g);m=mv(G); stats[m]=stats.get(m,0)+1
            if m<16:continue
            ng=G
            if any(p.qfisom(G,mat(r['G']))!=0 for r in records):continue
            cnt=[int(p.qfminim(G,i,0,2)[0]) for i in range(16,31,2)]
            say('found',m,cnt,a,b,c)
            records.append(dict(G=ml(G),a=coeff(a),b=coeff(b),c=coeff(c),m=m,counts=cnt))
    say('summary',stats,len(records))
    mkout(OUT/'F7.json',dict(stats=stats,representatives=records))
if __name__=='__main__':main()
