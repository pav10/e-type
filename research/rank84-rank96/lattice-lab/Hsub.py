from gluesymm import *
import numpy as np
from glue import closure
from itertools import product
def ordmat(A,n=32):
    y=e(len(A))
    for i in range(1,n+1):
        y*=A
        if y==e(len(A)):return i
def repsH():
    j=read(IN/'P48.json')
    gg=[mat(v) for v in j['gensH']]
    seen=set()
    for n in (1,2,3,4,5,6):
        for w in product(gg,repeat=n):
            h=math.prod(w,start=e(48));a=ordmat(h)
            if a not in seen:
                seen.add(a);yield a,h
            if set((3,4,8,12,24,28))<=seen:return
def run(i):
    matS=read(IN/f'Haction{i}.json')
    A=closure([np.asarray(x,dtype=np.int64) for x in matS],np.eye(96,dtype=np.int64))
    J=list(map(lambda x:mat(x.tolist()),A))
    zord=[ordmat(x) for x in J]
    say('right',Counter(zord),[(o,int(p.trace(y))) for o,y in zip(zord,J)])
    f=mat(read(IN/'glue-H.json')[i]['f'])
    path=OUT/'glue'/f'H-{i}.json';rec=read(path);G=mat(rec['G'])
    B=p('x->matconcat([matid(48),0*x;x,2*matid(48)])')(f)
    bi=B**-1
    H={k:bi*dsum(w,w)*B for k,w in repsH()}
    say('left',list(H))
    checks=[]
    for a,y in enumerate(J):
        if zord[a] not in (2,4,8) or y==-e(96):continue
        if any(y in [w,-w,w**-1,-w**-1] for w in J[:a]):continue
        checks.append((a,y))
    todo=[]
    for ix in (3,4,8,12,24):
        if ix not in H:continue
        h=H[ix]
        for a,y in checks:
            t=y*h
            dim=96-int(p.matrank(t-1))
            if 0<dim<=48:todo.append((dim,a,ix,t))
    for a,y in checks:
        if zord[a]==2:todo.append((48,a,1,y))
    say('mixed eigenspaces',[(d,a,x) for d,a,x,g in todo])
    for d,a,ix,g in sorted(todo,key=lambda t:t[0]):
        L=p.matkerint(g-1)
        H1=gram(L,G)
        val,v=bkz_shortest(H1,block=26,target=8,input_coords=True)
        say('dim',d,a,ix,'det',p.factor(det(H1)),'min <=',val)
        if val<=8:
            w=L*col(v)
            assert 0<q(w,G)==val
            rec.update(norm=val,vector=list(map(int,w)),method='mixed fixed')
            mkout(path,rec)
            return
if __name__=='__main__':run(23)
