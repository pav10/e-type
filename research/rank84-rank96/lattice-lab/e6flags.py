from e6reduce import *
from craig import Cyclo,short,block2
def forms():
    out=[]
    for i,j,k,s,R in read(IN/'e6isoms.json'):
        if k==len(out):out.append(read(IN/f'e6c-{i}.json')[j])
    return out
def auts(obj):
    a,b,c=obj['a']*2,obj['b'],obj['c']
    h=gram6(b)
    G=block2(gram6(a),h,tr(h),gram6(c))
    L=p.qflllgram(G,1)
    H=gram(L,G)
    J=L**-1*dsum(J0,J0)*L
    assert H==mat(obj['H']) and J==mat(obj['J'])
    order,gens=p.qfauto([H,H*J])
    U=list(gens);ts=[]
    for k,j in enumerate(twists(J)):
        if k:
            R=iso(H,J,H,j)
            if R is not None:U.append(R);ts.append(k)
    say('automorphisms',order,'extra twists',ts)
    red=p.Mod(mat([[7]*6+[0]*6,[0]*6+[7]*6]),43)
    perms=[]
    for R in U:
        X=L*R*L**-1
        assert gram(X,G)==G
        Y=red*X
        A=mat([[Y[i,j]*p.Mod(7,43)**-1 for j in (0,6)] for i in range(2)])
        assert A*red==Y and p.matdet(A)!=0
        perms.append(ml(p.lift(A)))
    return perms
def image(A,i):
    a,b=A[0];c,d=A[1]
    x,y=(1,i) if i<43 else (0,1)
    r=(a*x+b*y)%43;s=(c*x+d*y)%43
    return s*pow(r,-1,43)%43 if r else 43
def lineorbs(perms):
    rem=set(range(44));orbs=[]
    while rem:
        i=min(rem)
        todo=[i];rem.remove(i)
        for j in todo:
            for t in perms:
                y=image(t,j)
                if y in rem:rem.remove(y);todo.append(y)
        orbs.append(todo)
    return orbs
def cover():
    out=[]
    for obj in forms():
        perms=auts(obj)
        o=lineorbs(perms)
        say('orbits',len(o),Counter(map(len,o)))
        out.append(dict(perms=perms,orbits=o))
    mkout(IN/'e6orbs.json',out)
if __name__=='__main__':cover()
