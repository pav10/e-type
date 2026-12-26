"""Rank-one K-sublattices in the C43:C7 family."""
from build43_7 import *
def mline(obj):
    b=gram6(obj['b'])
    return block2(gram6(obj['a']*2),b,tr(b),gram6(obj['c']))
def pair(obj,u,v):
    A,B=op(obj['a']*2),op(obj['b'])
    T=op(star(obj['b']));C=op(obj['c'])
    return op(star(u))*(A*op(u)+B*op(v))+op(star(v))*(T*op(u)+C*op(v))
def lista(obj,lim=4):
    H=mline(obj);L=p.qflllgram(H,1)
    Y=p.qfminim(gram(L,H),lim)
    assert int(Y[0])==2*len(Y[2])
    B=Y[2];W=L*B
    axes={}
    for w in W:
        u,v=list(map(int,w[:6])),list(map(int,w[6:]))
        r=sum(u)%43;s=sum(v)%43
        h=s*pow(r,-1,43)%43 if r else 43 if s else 44
        a=elm(pair(obj,u,v))
        assert a[:3]==a[3:] and -sum(a)==43*int(q(w,H))
        ky=tuple(a[:3])
        axes.setdefault(ky,{})[h]=(u,v)
    return axes
def kelt(u,eta):
    return sum(h*t for h,t in zip(u,eta))
def axial(a,exp,F,eta):
    M=F.power(-exp)
    G=gram(M,F.B*kelt(a,eta))
    assert is_even(G)
    L=p.qflllgram(G,1)
    Q=gram(L,G)
    v,x=short(Q,14,25)
    w=43*M*L*col(x)
    assert Z(w)
    return v,w
def screen(t,lim=4):
    F,eta=cyclo()
    obj=forms()[t]
    ranks=lista(obj,lim)
    say('rep',t,'axes',len(ranks),'types',Counter(det(realop(list(k)))//43 for k in ranks))
    records={}
    todo={(i,j) for i in [0,1,2,3] for j in (range(44) if i!=3 else (0,))}
    for k in sorted(ranks,key=lambda v:det(realop(list(v)))):
        delta=det(realop(list(k)))//43
        hlist=list(ranks[k].keys())
        for i in [3,2,1,0]:
            L=[j for j in hlist if (i,j) in todo]
            if i==3 and (3,0) in todo:L=[0]
            if not L:continue
            if delta>500:continue
            v,w=axial(list(k)*2,6-i,F,eta)
            if v>14:continue
            for j in L:
                if i==3:u,y=next(iter(ranks[k].values()))
                else:u,y=ranks[k][j]
                z=list(map(int,kelt(u,eta)*w))+list(map(int,kelt(y,eta)*w))
                records[f'{t}-{i}-{j}']=[v,z]
                todo.remove((i,j))
            say('axis',delta,i,v,len(L),'left',Counter(k[0] for k in todo))
        if not todo:break
    mkout(IN/f'e6-axis-{t}.json',records)
    say('left',t,Counter(i for i,j in todo))
if __name__=='__main__':
    for i in (0,1):screen(i)
