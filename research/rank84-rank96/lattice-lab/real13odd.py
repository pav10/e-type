from real13classes import *
T=np.arange(65536);I=1<<np.arange(16)
vec=((T[:,None]>>np.arange(16))&1)
def orbit_F4(G,V,H):
    g=np.array(G.python(),np.int64);v=np.array(V.python(),np.int64)
    assert not np.any((g@v).diagonal()%2)
    z=((vec@g*vec).sum(axis=1)%4==0)&((vec@(g@v)*vec).sum(axis=1)%4==0)
    m=(vec@v.T%2)@I
    y=np.minimum(np.minimum(T,m),m[m])
    sel=T[z&(y==T)&(T>0)]
    assert len(sel)==5525
    gen=[y[(vec@np.array(w.python(),np.int64).T%2)@I] for w in H]
    A=np.ones(len(T),bool);A[sel]=False
    bins=[]
    for u in sel:
        if A[u]:continue
        todo=[u];A[u]=True
        for w in todo:
            for t in gen:
                j=t[w]
                if not A[j]:todo.append(j);A[j]=True
        bins.append((col(vec[u].tolist()),len(todo)))
    assert sum(d for _,d in bins)==5525
    return bins
def two_nb(G,V,x):
    B=tr(p.Mat([G*x,G*V*x]))
    K=p.lift(p.matker(p.Mod(B,2)))
    base=p.matconcat([2*K,4*e(16)])
    y,z=map(lambda i:e(16)[int(i)-1],p.matindexrank(p.Mod(B,2))[1])
    assert len(K)==14
    for i,j in product((0,1),repeat=2):
        u=x+2*(i*y+j*z)
        if int(q(u,G))%8==0 and int(q(u,G*V))%8==0:continue
        X=p.mathnf(p.matconcat([base,p.Mat([u,V*u])]))
        J,U=change(G,V,X/2)
        verify(J,U);assert not is_even(J)
        yield J,U
def inv(G,V):
    n,_,R=p.qfminim(G,2,1000)
    g=np.array(G.python(),np.int64);u=np.array(V.python(),np.int64)
    X=np.array(R.python(),np.int64)
    q=X.T@g@X
    if min(q.diagonal())==1:return None
    assert int(n)==224
    h=X.T@g@u@X
    q=(q*q);q=q+1000*h*h
    d=h.diagonal()
    W=(d[:,None]==np.arange(-1,8)[None,:])*1
    L=q@W
    return tuple(sorted(Counter(tuple(x) for x in np.column_stack((d,L)).tolist()).items()))
def loop():
    reps=read(IN/'real13even.json')
    tt=time.time()
    candidates=0;mass=Fr();runners=[];occ={}
    for k,r in enumerate(reps):
        G,V=mat(r['G']),mat(r['V']);H=[mat(h) for h in r['aut']]
        bins=orbit_F4(G,V,H)
        z=0
        for x,l in bins:
            for A,B in two_nb(G,V,x):
                z+=1
                key=inv(A,B)
                if key is None:continue
                candidates+=1;mass+=Fr(l,2*r['order'])
                if key in occ:
                    d=occ[key]
                    runners[d]['weights'].append([k,l])
                    continue
                d=len(runners)
                occ[key]=d
                runners.append(dict(G=ml(A),V=ml(B),weights=[[k,l]]))
        assert z==3*len(bins)
        say(k,'line orbits',len(bins),'number',candidates,'invariants',len(occ),'mass',float(mass),'in',round(time.time()-tt,1))
        mkout(IN/'real13odd.json',runners)
if __name__=='__main__':loop()
