from space13 import *
from etype.core import _kron
def sc13(Cs,m,H,neg=False):
    gen=2;ell=12//m
    assert len(Cs)==ell
    ts=[m*(i+1)-(m//2 if neg else 0) for i in range(ell)]
    B=p.matconcat([_kron(p.Mat(col([pow(gen,-j*t,13) for j in range(ell)])),C) for t,C in zip(ts,Cs) if len(C)>0])
    X=p.mathnf(p.matconcat([p.lift(p.Mod(B,13)),13*e(8*ell)]),4)[0]
    R=e(ell) if neg else e(ell)+m*p.matrix(ell,ell,[1]*(ell*ell))
    Z0=gram(X,_kron(R,H))/13
    assert Z(Z0) and det(Z0)==1
    V=p.qflllgram(Z0,1)
    return X*V,gram(V,Z0)
def ort(A,H):
    if len(A)==0:return e(8)
    return p.lift(p.matker(p.Mod(tr(A)*H,13)))
def member(U,d,j):
    if not d:return p.matrix(8,0)
    return p.lift(p.Mod(U*mat(sp(d)[j].tolist()),13))
def witness(Cs,m,H,s=1,method=0):
    X,G=sc13(Cs,m,H,s==-1)
    lim=9//m
    if method==0:
        if min(int(G[j,j]) for j in range(len(G)))<=lim:
            k=min(range(len(G)),key=lambda j:G[j,j])
            return list(map(int,X[k]))
        q=p.qfminim(G,lim,1)
        return list(map(int,X*q[2][0])) if q[0] else []
    v,x=bkz_shortest(G,block=method,target=lim,input_coords=True)
    return list(map(int,X*col(x))) if v<=lim else []
def base13(a):
    H=mat(a['G']);U=mat(a['U'])
    return witness([U,e(8)],6,H)
def eval13(a,check=''):
    f=PR/'stab13'
    f.mkdir(exist_ok=True)
    key=f"{a['code']}-{a['j']}"
    dest=f/(key+'.json')
    if dest.exists():return
    H,U=map(mat,[a['G'],a['U']]);z=dict(key=key,U=a['U'],G=a['G'])
    v=base13(a)
    z['f6']=v
    if v:
        say(key,'fixed 6 eliminated')
        mkout(dest,z);return
    t0=time.monotonic();stats=Counter()
    entries=[]
    for d,js in enumerate(a['classes']):
        for j in js:
            V=member(U,d,j)
            D=ort(V,H)
            h=witness([V,D,e(8)],4,H)
            k=witness([V,U,D],4,H,-1)
            l=r=None
            for i,b in enumerate([h,k]):
                if not b:stats[i,d]+=1
            entries.append([d,j,h,k,l,r])
    z['entries']=entries
    mkout(dest,z)
    say(key,len(entries),sorted(stats.items()),round(time.monotonic()-t0,2))
if __name__=='__main__':
    args=sys.argv[1:]
    for x in sorted(read(IN/'sub13.json'),key=lambda a:sum(map(len,a['classes']))):
        if not args or x['code'] in args:eval13(x)
