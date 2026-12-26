from Q13aut import *
import heapq
@lru_cache(1)
def idems():
    R=model()[5]
    A=[arr(x)for x in R]
    Y=[]
    for z in product(range(3),repeat=8):
        W=sum(t*a for t,a in zip(z,A))%3
        if not W.any() or np.any((W@W-W)%3):continue
        if p.matrank(p.Mod(pack(W),3))!=2:continue
        if any(any((W@k@w%3).any()for k in A)for w,v in Y):continue
        Y.append((W,z))
        if len(Y)==2:break
    return [v for W,v in Y]
def points():
    A=[(0,)*i+(1,)+v for i in reversed(range(8))for v in product(range(3),repeat=7-i)]
    V=np.array(A,np.int64)
    U=np.full(3**8,-1,np.int32)
    U[V@3**np.arange(8)]=np.arange(len(V))
    assert len(V)==3280
    return V,U
def orbits(R,gens,prime=0):
    C=idems()[prime]
    M=sum(a*y for a,y in zip(C,R))
    X=p.matimage(p.Mod(M,3))
    assert len(X)==8
    V,U=points()
    perms=[]
    for g in gens:
        T=p.matinverseimage(X,g*X)
        assert X*T==g*X
        H=V@arr(p.lift(T)).T%3
        H=H*H[np.arange(len(H)),np.argmax(H>0,axis=1),None]%3
        pi=U[H@3**np.arange(8)]
        assert len(set(pi.tolist()))==len(V) and pi.min()==0
        if np.any(pi!=np.arange(len(pi))):perms.append(pi)
    seen=set()
    for i in range(len(V)):
        if i in seen:continue
        seen.add(i);todo=[i]
        for h in todo:
            for pi in perms:
                y=int(pi[h])
                if y not in seen:todo.append(y);seen.add(y)
        w=X*col(V[i].tolist())
        Y=p.lift(p.matimage(p.Mat([a*w for a in R])))
        assert len(Y)==2
        yield Y,len(todo)
def nb3(G,R,x):
    L=tr(x)*G;T=p.Mod(L,3);U=p.lift(p.matker(T))
    assert len(U)==30
    ids=p.matindexrank(T)[1]
    W=p.Mat([e(32)[int(i)-1] for i in ids])
    V=p.lift(W*(T*W)**-1)
    h=gram(x,G)/3
    assert Z(h)
    for j in range(3):
        B=mat([[int(h[0,0])%3,j],[(-int(h[0,1])-j)%3,int(h[1,1])%3]])
        Y=x+3*V*B
        assert is_even(gram(Y,G)/9)
        C=p.mathnfmodid(p.matconcat([3*U,Y]),9)/3
        A=gram(C,G)
        S=p.qflllgram(A,1)
        C*=S;A=gram(S,A)
        D=C**-1
        O=[D*b*C for b in R]
        assert all(Z(t)for t in O) and is_even(A) and det(A)==13**16
        yield A,O,C
def check():
    G,R,P=initial()
    F,T=frame(G,R,d=4)
    a,g=group(F,T,G,R)
    say('identity',a,idems())
    for x,m in orbits(R,g):
        say('orbit',m)
        for A,W,H in nb3(G,R,x):
            t=time.time();F,T=frame(A,W,d=4)
            say('norm',p.qfrep(A,5,1),'frame',F[0],len(T[0]),'time',time.time()-t)
            b,h=group(F,T,A,W)
            say('aut',b,'gens',len(h),'time',time.time()-t)
if __name__=='__main__':
    p.allocatemem(1800000000,silent=True)
    check()
