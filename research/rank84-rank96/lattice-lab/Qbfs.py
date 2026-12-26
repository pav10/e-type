from mixcore import *
from q17classes import equiv
@lru_cache(1)
def fixedH():
    G,S,T,O,B,R=structure('Q')
    F,K=fixed(G,S,T)
    for v in p.qfminim(F,12,3000)[2]:
        q0=K*v
        X=p.Mat([a*q0 for a in O])
        H=gram(X,G)/3
        if abs(det(H))==1:
            assert Z(K**-1*X) if len(K)==len(G) else is_even(H)
            return H,q0
    raise RuntimeError
@lru_cache(1)
def idems():
    G,S,T,O,B,R=structure('Q')
    R=list(map(arr,R));V=[]
    for u in product(range(2),repeat=8):
        M=sum(v*z for v,z in zip(u,R))%2
        if not np.any(M) or not np.array_equal(M@M%2,M):continue
        if p.matrank(p.Mod(mat(M.tolist()),2))!=2:continue
        if any(any(np.any(M@k@x%2) for k in R) for x,v in V):continue
        V.append((M,u))
    assert len(V)==2
    return [v for M,v in V]
def submods8(R):
    for v in idems():
        X=p.lift(p.matimage(p.Mod(sum(z*A for z,A in zip(v,R)),2)))
        assert len(X)==6
        for coeff in list(product([0,1],repeat=6))[1:]:
            w=X*col(coeff)
            Y=p.lift(p.matimage(p.Mod(p.Mat([a*w for a in R]),2)))
            assert len(Y)==2
            yield Y
def orbits8(R,g):
    def line(Y):
        return tuple(sorted((1<<np.arange(24))@(arr(p.lift(p.Mod(Y,2)))@np.array([[1,0,1],[0,1,1]])%2)))
    d={line(y):y for y in submods8(R)}
    assert len(d)==126
    while d:
        _,y=d.popitem()
        todo=[y]
        for b in todo:
            for a in g:
                z=line(a*b)
                if z in d:todo.append(d.pop(z))
        yield y,len(todo)
def bfs():
    H,q0=fixedH()
    start=time.time();F=diag(H,3)
    G0,R0,I=init('Q')
    target=Fr(237431,362880);states=[];mass=Fr();idx={};data=[]
    import quaternion_frame as qf
    frames=[]
    def add(G,R,P):
        nonlocal mass
        E0=gram(P,F)
        assert is_even(E0) and det(E0)==1
        fixedroots=int(p.qfminim(E0,2,1)[0])
        key=(tuple(map(int,p.qfrep(G,6,1))),fixedroots)
        R1=[e(24)]+R
        for i in idx.get(key,[]):
            w=next(qf.isoms(frames[i],G,R,True),None)
            if w is not None:
                x=mat(w.tolist())
                assert gram(x,G)==states[i][0] and all(a*x==x*b for a,b in zip(R,states[i][1]))
                return i
        if len(states):
            u,g,fr=qf.autos(G,R)
        else:u,g=aut(G,R1);fr=qf.frame(G,R)[0]
        frames.append(fr)
        i=len(states)
        idx.setdefault(key,[]).append(i)
        states.append((G,R,P,g))
        mass+=Fr(1,u);den=int(p.denominator(P))
        assert gram(P,G0)==G and all(a*P==P*b for a,b in zip(R0,R))
        data.append(dict(P=ml(P*den),den=den,aut=[ml(a)for a in g],order=u,fixedroots=fixedroots))
        mkout(IN/'Qframes.json',data)
        say('class',i,'key',key,'aut',u,'mass',mass,'remaining',target-mass,'percent',round(100*float(mass/target),4),'t',round(time.time()-start,2))
        return i
    add(*init('Q'))
    for i,(G,R,P,H) in enumerate(states):
        for x,v in orbits8(R,H):
            for g,r,X in nb2(G,R,x):
                add(g,r,P*X)
                if mass>=target:break
            if mass>=target:break
        if mass>=target:break
        say('end of',i)
    say('total',len(states),'mass',mass,'target',target)
    assert mass==target
if __name__=='__main__':
    p.allocatemem(1400000000,silent=True);bfs()
