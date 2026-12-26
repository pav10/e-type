from q17lattices import *
def chrono(*args):return time.process_time()
@lru_cache(6)
def prepared(i,j):
    Q,C,X=space(i,j)
    T=p.qflllgram(Q,1)
    H=gram(T,Q)
    P=arr(T)
    return H,C@P%17,P
def trial(i,j,h,profile=False):
    Q,A,T=prepared(i,j)
    t=[chrono()]
    W=constraints(L[h],j)@A%17
    H=p.lift(p.matker(p.Mod(mat(W.tolist()),17)))
    K=p.mathnf(p.matconcat([H,17*e(96)]))
    t.append(chrono())
    G=gram(K,Q)/17
    t.append(chrono())
    U=p.qflllgram(G,1)
    t.append(chrono())
    X=K*U
    B=gram(U,G)
    n,r=min((int(B[k,k]),k) for k in range(96))
    t.append(chrono())
    if n>8:
        n,x=bkz_shortest(B,block=28,target=8,input_coords=True)
        y=X*col(x)
    else:y=X[r]
    t.append(chrono())
    x=(T@np.array(list(map(int,y)),np.int64)).tolist()
    if n<=8:assert verify(i,j,h,x)==n
    if profile:say(i,j,h,n,np.round(np.diff(t),3))
    return n,x
if __name__=='__main__':
    p.allocatemem(2000000000,silent=True)
    for i in map(int,sys.argv[1:]):
        for j in [1,2,3,4]:
            for h in [0,298,4380]:
                trial(i,j,h,True)
