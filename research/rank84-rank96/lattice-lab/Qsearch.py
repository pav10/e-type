from Qbfs import *
from etype.core import bkz_shortest
def invols(f):
    if f['fixedroots']:return []
    gs=[np.array(x,dtype=np.int64)for x in f['aut']]
    I=np.eye(24,dtype=np.int64)
    seen={I.tobytes()};V=[I]
    for v in V:
        for x in gs:
            y=x@v;t=y.tobytes()
            if t not in seen:seen.add(t);V.append(y)
    assert len(V)==f['order']
    return [x for x in V[1:] if not np.array_equal(x,-I) and np.array_equal(x@x,I)]
def liftq(P,h):
    G,S,T,O,B,R=structure('Q')
    v=p.matinverseimage(p.Mat([vect(a)for a in O]),vect(e(32)))
    assert Z(v)
    N=P*h*P**-1
    def row(i):
        def block(j):
            y=col([sum(N[8*i+k,8*j+l]*v[l]for l in range(8)) for k in range(8)])
            return sum(a*b for a,b in zip(y,O))
        return p.matconcat([block(j)for j in range(3)])
    U=tr(p.matconcat([tr(row(i))for i in range(3)]))
    assert gram(U,diag(G,3))==diag(G,3)
    return U
def run(i,f,mode=False):
    P=mat(f['P'])/f['den']
    z=invols(f)
    L,W,(S,T)=tensor(P,'Q')
    assert det(L)==1 and is_even(L)
    a=OUT/'Q';a.mkdir(exist_ok=True)
    d=int(p.denominator(W))
    val=dict(W=ml(W*d),d=d,G=ml(L))
    mkout(a/f'Q{i}.json',val)
    if z:
        U=liftq(P,mat(z[0].tolist()));j=W**-1*U*W
        assert Z(j) and j**2==1
        t=j if p.trace(j)<0 else -j
        E=p.matkerint(t-1)
        H=gram(E,L)
        n0,r,X=p.qfminim(H,8,1)
        say(i,'invol rank',len(E),'vectors',n0)
        assert n0
        w=E*X[0]
    else:
        g=S*T
        if g**3==-1:g=-g
        J=p.matkerint(e(96)+g+g*g)
        A=gram(J,L)
        n,v=bkz_shortest(A,block=47,target=8,input_coords=True)
        w=J*col(v)
    n=int(q(w,L))
    assert n>0
    say(i,'norm',n)
    val.update(n=n,w=list(map(int,w)))
    mkout(a/f'Q{i}.json',val)
if __name__=='__main__':
    p.allocatemem(1500000000,silent=True)
    f=read(IN/'Qframes.json')
    for i,v in enumerate(f):
        if not v['fixedroots']:say(i,'aut',v['order'],'invols',len(invols(v)))
    for j in map(int,sys.argv[1:]):
        run(j,f[j])
