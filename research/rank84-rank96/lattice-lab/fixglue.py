"""Order-three fixed space of the diagonal action on the H gluings."""
from base import *
from itertools import product
def find3(gen):
    for i in range(1,6):
        for idx in product(gen,repeat=i):
            h=math.prod(idx,start=e(len(gen[0])))
            for a in (h,h**2,h**4,h**8):
                if a**3==e(len(a)) and a!=e(len(a)):return a
def tst():
    obj=read(IN/'P48.json');G=mat(obj['G']);h=find3(list(map(mat,obj['gensH'])))
    W=p.matkerint(h-e(len(G)));assert len(W)==16
    A=gram(W,G)
    say('base',p.factor(det(A)),mv(A))
    for i,z in enumerate(read(IN/'glue-H.json')):
        path=OUT/'glue'/f'H-{i}.json'
        x=read(path);f=mat(z['f'])
        if x['norm']<=8:continue
        g=p.lift(p.matinverseimage(p.Mod(W,2),p.Mod(f*W,2)))
        C=p('(W,h)->matconcat([W,W*0;h,W])')(W,(W*g-f*W)/2)
        assert Z(C)
        gi=mat(x['G']);H=gram(C,gi)
        assert len(H)==32
        T=p.qflllgram(H,1)
        r,m,V=p.qfminim(gram(T,H),8,1)
        if not r:
            say(i,p.factor(det(H)),"no vector below 10");continue
        v=C*T*V[0];n=int(q(v,gi))
        say(i,p.factor(det(H)),n,int(r))
        if 0<n<=8:
            x.update(norm=n,vector=list(map(int,v)),method='C3 fixed')
            mkout(path,x)
if __name__=='__main__':tst()
