from mixcore import *
def fixed_model():
    G,S,T,O,B,R=structure('P')
    K=(T-1)**-1;H=gram(K,G)
    assert is_even(H) and det(H)==1 and Z(G*K)
    K*=p.qflllgram(H,1);H=gram(K,G)
    V=p.lift(p.Mod(17*K,17))
    ix=[int(i)-1 for i in p.matindexrank(p.Mod(V,17))[0]]
    assert len(ix)==2
    F=p.Mat([tr(V)[j] for j in ix])
    D=tr(F)
    return H,K,D
def short_data():
    path=OUT/'P_short.npz'
    if path.exists():return np.load(path)['X']
    H,K,D=fixed_model()
    say('start B_T',min(H[i,i]for i in range(32)))
    n,_,W=p.qfminim(H,4,100000)
    say(n,len(W))
    assert n==2*len(W)
    X=arr(W).T
    V=np.vstack((X,-X));nr=(V*(V@arr(H))).sum(axis=1)
    d=V@arr(D).T%17
    say(Counter(nr.tolist()),'cosets',Counter(Counter(map(tuple,d.tolist())).values()))
    np.savez_compressed(path,X=V.astype(np.int16))
    return V
def form_m(m):
    f=read(IN/f'Pnew{m}.json')
    P=mat(f['P'])/int(f['den'])
    G=gram(P,init('P',m)[0])
    return P,G
def images(m):
    P,M=form_m(m);O=structure()[3]
    def column(v):
        return tr(p.matconcat([tr(sum(u*w for u,w in zip(v[i:i+4],O)))for i in range(0,4*m,4)]))
    A=p.qfminim(M)[2]
    x=column(P*A[0]);G0=structure()[0]
    den=diag(G0,m)
    v=q(A[0],M)//2
    assert gram(x,den)==v*G0
    out=[]
    for y in A[1:]:
        z=column(P*y)
        r=G0**-1*tr(x)*den*z
        h=int((G0**-1*gram(r,G0))[0,0])
        if h==v*v:continue
        out.append((h,y,z,r))
        if h==(2 if m==3 else 6):break
    say('m',m,'cross',Counter(o[0] for o in out))
    h,w,z,r=max(out,key=lambda u:u[0])
    assert gram(r,G0)==h*G0
    return x,z,r,int(v)
def study(m):
    t=time.time();x,z,r,v=images(m);H,K,D=fixed_model()
    X=short_data().astype(np.int64)
    d=(X@arr(D).T%17)
    R=K**-1*r*K;assert Z(R)
    A=arr(H*R)
    assert max(abs(A).ravel())<1000
    W=(A@X.T).astype(float)
    cases=Counter();found={}
    for j in range(18):
        r0=np.array([1,j]) if j<17 else np.array([0,1])
        ix=np.flatnonzero((d==r0).all(axis=1))
        ix=ix[:60]
        products=X[ix].astype(float)@W
        l,g=np.where(products<=4-4*v)
        vert=d[g]@[1,17]
        ii,ids=np.unique(vert,return_index=True)
        cases[j]=len(ii)
        for kk,i in zip(ii,ids):found[(j,int(kk))]=[int(ix[l[i]]),int(g[i])]
    say('coverage',m,cases,sum(cases.values()),'time',time.time()-t)
    mkout(OUT/f'lines{m}.json',dict(x=ml(x*p.denominator(x)),z=ml(z*p.denominator(z)),den=[int(p.denominator(x)),int(p.denominator(z))],found=[[*k,*w]for k,w in found.items()]))
if __name__=='__main__':
    p.allocatemem(1200000000,silent=True)
    short_data()
    for i in map(int,sys.argv[1:]):study(i)
